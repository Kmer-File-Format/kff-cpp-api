/**
 * Malformed files: the values read from a file are checked before they are used (number of
 * kmers of a block, position of a minimizer, variables of a section, index sections, footer).
 * An invalid value raises kff::FormatError instead of reading or writing out of the buffers.
 *
 * The blocks are read from the disk (read cache: fast path of the block functions) and from the
 * memory of a file closed without saving (field by field: slow path).
 */
#include <functional>

#include "framework.hpp"
#include "helpers.hpp"

using namespace kfftest;

namespace {

/** Bytes of a file and the position of the field to corrupt */
struct Crafted {
	Bytes bytes;
	size_t field = 0;
};

/** Raw section of one block of nb_kmers kmers (k = 5, max = 200, data_size = 1) */
Crafted raw_file(uint64_t nb_kmers) {
	Random rnd(60);
	Crafted c;
	c.bytes = header_bytes();
	c.bytes += variables_bytes({{"data_size", 1}, {"k", 5}, {"max", 200}});
	c.field = c.bytes.size() + 1 + 8;  // after 'r' and the number of blocks
	c.bytes += raw_section_bytes({random_block(rnd, 5, nb_kmers, 1)}, 5, 200);
	c.bytes += Bytes{'K', 'F', 'F'};
	return c;
}

/** Minimizer section of one block of 5 kmers (k = 10, m = 4, max = 20, data_size = 1): the field
 * is the position of the minimizer (1 byte), the number of kmers is in the byte before. */
Crafted minimizer_file(uint64_t mini_pos) {
	Random rnd(61);
	Crafted c;
	c.bytes = header_bytes();
	c.bytes += variables_bytes({{"data_size", 1}, {"k", 10}, {"m", 4}, {"max", 20}});
	Block block;
	block.sequence = rnd.sequence(14);
	block.data = rnd.bytes(5);
	block.mini_pos = mini_pos;
	c.field = c.bytes.size() + 1 + 1 + 8 + 1;  // 'm', minimizer, number of blocks, number of kmers
	c.bytes += minimizer_section_bytes("ACGT", {block}, 10, 20);
	c.bytes += Bytes{'K', 'F', 'F'};
	return c;
}

/** Runs check on the file of the given bytes, read from the disk then from the memory */
void on_disk_and_in_memory(const TempDir & dir, const Bytes & bytes, const std::function<void(Kff_file &)> & check) {
	const std::string name = dir.file("malformed.kff");
	write_file(name, bytes);
	{
		Kff_file file(name, "r");
		check(file);
	}
	// Same bytes kept in memory (the first 8 bytes are written by the constructor)
	Kff_file file(dir.file("memory.kff"), "w");
	file.set_indexation(false);
	file.write(bytes.data() + 8, bytes.size() - 8 - 3);
	file.close(false);
	CHECK_EQ(file.file_size, (uint64_t)0);
	file.open("r");
	check(file);
}

} // namespace

TEST_CASE("malformed: a block with more kmers than max or without kmer") {
	TempDir dir;
	for (uint8_t nb_kmers : {(uint8_t)201, (uint8_t)255, (uint8_t)0}) {
		Crafted c = raw_file(200);
		CHECK_EQ(c.bytes[c.field], 200);
		c.bytes[c.field] = nb_kmers;
		Bytes seq(1000), data(1000);
		on_disk_and_in_memory(dir, c.bytes, [&](Kff_file & file) {
			Section_GV sgv(&file);
			const uint64_t start = file.tellp();
			Section_Raw first(&file);
			CHECK_THROWS_AS(first.read_compacted_sequence(seq.data(), data.data()), kff::FormatError);
			file.jump_to(start);
			Section_Raw second(&file);
			CHECK_THROWS_AS(second.read_compacted_sequence(seq.data()), kff::FormatError);
			file.jump_to(start);
			Section_Raw third(&file);
			CHECK_THROWS_AS(third.jump_sequence(), kff::FormatError);
		});
		write_file(dir.file("reader.kff"), c.bytes);
		uint8_t * kmer = nullptr;
		uint8_t * kmer_data = nullptr;
		Kff_reader reader(dir.file("reader.kff"));
		CHECK_THROWS_AS(reader.next_kmer(kmer, kmer_data), kff::FormatError);
		Kff_reader block_reader(dir.file("reader.kff"));
		uint8_t * seq_ptr = seq.data();
		uint8_t * data_ptr = data.data();
		CHECK_THROWS_AS(block_reader.next_block(seq_ptr, data_ptr), kff::FormatError);
	}
}

TEST_CASE("malformed: a minimizer out of its sequence") {
	TempDir dir;
	// Sequence of 14 nucleotides, minimizer of 4: positions 0 to 10
	for (uint64_t mini_pos : {11, 14, 31}) {
		Crafted c = minimizer_file(10);
		CHECK_EQ(c.bytes[c.field - 1], 5);
		CHECK_EQ(c.bytes[c.field], 10);
		c.bytes[c.field] = (uint8_t)mini_pos;
		Bytes seq(1000), data(1000);
		on_disk_and_in_memory(dir, c.bytes, [&](Kff_file & file) {
			Section_GV sgv(&file);
			const uint64_t start = file.tellp();
			uint64_t position = 0;
			Section_Minimizer first(&file);
			CHECK_THROWS_AS(first.read_compacted_sequence_without_mini(seq.data(), data.data(), position), kff::FormatError);
			file.jump_to(start);
			Section_Minimizer second(&file);
			CHECK_THROWS_AS(second.read_compacted_sequence_without_mini(seq.data(), position), kff::FormatError);
			file.jump_to(start);
			Section_Minimizer third(&file);
			CHECK_THROWS_AS(third.read_compacted_sequence(seq.data(), data.data()), kff::FormatError);
			file.jump_to(start);
			Section_Minimizer fourth(&file);
			CHECK_THROWS_AS(fourth.read_compacted_sequence(seq.data()), kff::FormatError);
		});
		write_file(dir.file("reader.kff"), c.bytes);
		uint8_t * kmer = nullptr;
		uint8_t * kmer_data = nullptr;
		Kff_reader reader(dir.file("reader.kff"));
		CHECK_THROWS_AS(reader.next_kmer(kmer, kmer_data), kff::FormatError);
	}
	// The last valid position is read
	Crafted c = minimizer_file(10);
	write_file(dir.file("valid.kff"), c.bytes);
	Kff_reader reader(dir.file("valid.kff"));
	uint64_t nb_kmers = 0;
	uint8_t * kmer = nullptr;
	uint8_t * data = nullptr;
	while (reader.next_kmer(kmer, data))
		nb_kmers += 1;
	CHECK_EQ(nb_kmers, (uint64_t)5);
}

TEST_CASE("malformed: invalid variables of a section") {
	TempDir dir;
	struct Case { std::vector<std::pair<std::string, uint64_t>> vars; char type; };
	const uint64_t huge = uint64_t(1) << 61;
	const Case cases[] = {
		{{{"data_size", 1}, {"k", 0}, {"max", 10}}, 'r'},
		{{{"data_size", 1}, {"k", 5}, {"max", 0}}, 'r'},
		{{{"data_size", 1}, {"k", huge}, {"max", 10}}, 'r'},
		{{{"data_size", huge}, {"k", 5}, {"max", 10}}, 'r'},
		{{{"data_size", 1}, {"k", 5}, {"m", 6}, {"max", 10}}, 'm'},
		{{{"data_size", 1}, {"k", 0}, {"m", 0}, {"max", 10}}, 'm'},
	};
	for (const Case & c : cases) {
		// Reading: the file is invalid
		Bytes bytes = header_bytes();
		bytes += variables_bytes(c.vars);
		bytes += Bytes{(uint8_t)c.type};
		bytes += Bytes(16, 0);
		bytes += Bytes{'K', 'F', 'F'};
		write_file(dir.file("vars.kff"), bytes);
		{
			Kff_file file(dir.file("vars.kff"), "r");
			Section_GV sgv(&file);
			if (c.type == 'r')
				CHECK_THROWS_AS(Section_Raw section(&file), kff::FormatError);
			else
				CHECK_THROWS_AS(Section_Minimizer section(&file), kff::FormatError);
		}
		CHECK_THROWS_AS(Kff_reader reader(dir.file("vars.kff")), kff::FormatError);

		// Writing: the caller gave the values
		Kff_file file(dir.file("written.kff"), "w");
		Section_GV sgv(&file);
		for (const auto & var : c.vars)
			sgv.write_var(var.first, var.second);
		sgv.close();
		if (c.type == 'r')
			CHECK_THROWS_AS(Section_Raw section(&file), kff::UsageError);
		else
			CHECK_THROWS_AS(Section_Minimizer section(&file), kff::UsageError);
		file.close(false);
	}
}

/** Valid indexed file with one raw section: bytes and position of its index section */
static Bytes indexed_file(const TempDir & dir, uint64_t & index_position) {
	const std::string name = dir.file("indexed.kff");
	{
		Kff_file file(name, "w");
		Section_GV sgv(&file);
		sgv.write_var("k", 5);
		sgv.write_var("max", 10);
		sgv.write_var("data_size", 0);
		sgv.close();
		Section_Raw sr(&file);
		Bytes seq = encode("ACGTACG");
		sr.write_compacted_sequence(seq.data(), 7, nullptr);
		sr.close();
		file.close();
	}
	Kff_file file(name, "r");
	index_position = file.footer->vars.at("first_index");
	return read_file(name);
}

TEST_CASE("malformed: index sections and footer") {
	TempDir dir;
	uint64_t index_position = 0;
	const Bytes valid = indexed_file(dir, index_position);
	CHECK_EQ(valid[index_position], 'i');
	uint64_t nb_entries = 0;
	for (size_t i = 1; i <= 8; i++)
		nb_entries = (nb_entries << 8) | valid[index_position + i];
	CHECK_EQ(nb_entries, (uint64_t)2);  // the 'v' and the 'r' sections
	const uint64_t index_end = index_position + 1 + 8 + 9 * nb_entries + 8;

	// The next index section is the index section itself
	Bytes loop = valid;
	const Bytes back = big_endian(-(int64_t)(index_end - index_position), 8);
	std::copy(back.begin(), back.end(), loop.begin() + index_end - 8);
	write_file(dir.file("loop.kff"), loop);
	CHECK_THROWS_AS(Kff_file(dir.file("loop.kff"), "r"), kff::FormatError);

	// The next index section is out of the file
	Bytes outside = valid;
	const Bytes far = big_endian(1 << 20, 8);
	std::copy(far.begin(), far.end(), outside.begin() + index_end - 8);
	write_file(dir.file("outside.kff"), outside);
	CHECK_THROWS_AS(Kff_file(dir.file("outside.kff"), "r"), kff::FormatError);

	// footer_size larger than the file (its value is just before the final signature)
	Bytes footer = valid;
	const Bytes size = big_endian(1 << 20, 8);
	std::copy(size.begin(), size.end(), footer.end() - 3 - 8);
	write_file(dir.file("footer.kff"), footer);
	CHECK_THROWS_AS(Kff_file(dir.file("footer.kff"), "r"), kff::FormatError);

	// Index section that is not discovered when the file is opened (no footer, not the first
	// section), with more entries than the file can contain: the reader jumps over it
	Bytes index = {'i'};
	index += big_endian(uint64_t(1) << 40, 8);
	index += Bytes(8, 0);
	Bytes bytes = header_bytes();
	bytes += variables_bytes({{"data_size", 0}, {"k", 5}, {"max", 10}});
	bytes += index;
	bytes += Bytes{'K', 'F', 'F'};
	write_file(dir.file("long_index.kff"), bytes);
	Kff_file file(dir.file("long_index.kff"), "r");
	CHECK(file.index.empty());
	CHECK_THROWS_AS(Kff_reader reader(dir.file("long_index.kff")), kff::FormatError);
}

TEST_CASE("malformed: a minimizer longer than the file is not allocated") {
	// k = m = 2^40: a minimizer of 2^38 bytes, in a file of a few bytes
	TempDir dir;
	const uint64_t huge = uint64_t(1) << 40;
	Bytes bytes = header_bytes();
	bytes += variables_bytes({{"data_size", 0}, {"k", huge}, {"m", huge}, {"max", 10}});
	bytes += Bytes{'m'};
	bytes += Bytes(20, 0);
	bytes += Bytes{'K', 'F', 'F'};
	write_file(dir.file("huge_minimizer.kff"), bytes);
	{
		Kff_file file(dir.file("huge_minimizer.kff"), "r");
		Section_GV sgv(&file);
		CHECK_THROWS_AS(Section_Minimizer section(&file), kff::FormatError);
	}
	CHECK_THROWS_AS(Kff_reader reader(dir.file("huge_minimizer.kff")), kff::FormatError);
}

TEST_CASE("malformed: a reader that raised an error cannot be used anymore") {
	TempDir dir;
	// Two raw sections, the block of the second one is invalid
	Crafted first = raw_file(3);
	Crafted second = raw_file(200);
	Bytes bytes(first.bytes.begin(), first.bytes.end() - 3);
	const size_t second_start = bytes.size();
	bytes += slice(second.bytes, header_bytes().size(), second.bytes.size());
	bytes[second_start + (second.field - header_bytes().size())] = 201;
	write_file(dir.file("second_invalid.kff"), bytes);

	Kff_reader reader(dir.file("second_invalid.kff"));
	uint8_t * kmer = nullptr;
	uint8_t * data = nullptr;
	for (int i = 0; i < 3; i++)
		CHECK(reader.next_kmer(kmer, data));
	CHECK_THROWS_AS(reader.next_kmer(kmer, data), kff::FormatError);
	// The position in the file is unknown: the reader refuses to go on
	CHECK_THROWS_AS(reader.next_kmer(kmer, data), kff::UsageError);
	CHECK_THROWS_AS(reader.has_next(), kff::UsageError);
	Bytes seq(100), block_data(300);
	uint8_t * seq_ptr = seq.data();
	uint8_t * data_ptr = block_data.data();
	CHECK_THROWS_AS(reader.next_block(seq_ptr, data_ptr), kff::UsageError);
}
