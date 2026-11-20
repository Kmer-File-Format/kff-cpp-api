#include <type_traits>

#include "framework.hpp"
#include "helpers.hpp"

using namespace kfftest;

struct Kmer {
	std::string sequence;
	Bytes data;
	uint64_t k;
};

/** File with raw and minimizer sections that change k, max and data_size */
static std::vector<Kmer> write_mixed_file(const std::string & name, const uint8_t encoding[4], bool indexed = true) {
	std::vector<Kmer> kmers;
	Random rnd(30);
	Kff_file file(name, "w");
	file.set_indexation(indexed);
	file.write_encoding(encoding[0], encoding[1], encoding[2], encoding[3]);

	auto add_kmers = [&](const Block & block, uint64_t k, uint64_t data_size) {
		for (size_t i = 0; i + k <= block.sequence.size(); i++)
			kmers.push_back({block.sequence.substr(i, k),
			                 slice(block.data, i * data_size, (i + 1) * data_size), k});
	};

	struct Params { uint64_t k, m, max, data_size; char type; };
	const Params params[] = {
		{5, 0, 4, 1, 'r'}, {7, 0, 3, 0, 'r'}, {6, 3, 5, 2, 'm'}, {33, 0, 1, 3, 'r'},
		{6, 3, 5, 2, 'r'}, {31, 11, 40, 1, 'm'}, {64, 0, 9, 1, 'r'}};
	for (const Params & p : params) {
		Section_GV sgv(&file);
		sgv.write_var("k", p.k);
		sgv.write_var("max", p.max);
		sgv.write_var("data_size", p.data_size);
		if (p.type == 'm')
			sgv.write_var("m", p.m);
		sgv.close();

		if (p.type == 'r') {
			Section_Raw sr(&file);
			for (int i = 0; i < 25; i++) {
				Block block = random_block(rnd, p.k, rnd.between(1, p.max), p.data_size);
				Bytes seq = encode(block.sequence, encoding);
				sr.write_compacted_sequence(seq.data(), block.sequence.size(), block.data.data());
				add_kmers(block, p.k, p.data_size);
			}
			sr.close();
			// An empty section that must be skipped
			Section_Raw empty(&file);
			empty.close();
		} else {
			Section_Minimizer sm(&file);
			std::string minimizer = rnd.sequence(p.m);
			Bytes mini = encode(minimizer, encoding);
			sm.write_minimizer(mini.data());
			for (int i = 0; i < 25; i++) {
				Block block = random_block(rnd, p.k, rnd.between(1, p.max), p.data_size, minimizer);
				Bytes seq = encode(block.sequence, encoding);
				sm.write_compacted_sequence(seq.data(), block.sequence.size(), block.mini_pos, block.data.data());
				add_kmers(block, p.k, p.data_size);
			}
			sm.close();
		}
	}
	file.close();
	return kmers;
}

/** Enumerates the kmers of the file with next_kmer and compares them to the expected ones */
static void check_next_kmer(const std::string & name, const std::vector<Kmer> & expected, const uint8_t encoding[4]) {
	Kff_reader reader(name);
	CHECK_EQ(reader.get_encoding()[0], encoding[0]);
	CHECK_EQ(reader.get_encoding()[3], encoding[3]);
	uint8_t * kmer = nullptr;
	uint8_t * data = nullptr;
	size_t idx = 0;
	while (reader.has_next()) {
		CHECK(reader.next_kmer(kmer, data));
		CHECK(idx < expected.size());
		CHECK_EQ(reader.k, expected[idx].k);
		CHECK_EQ(decode(kmer, reader.k, encoding), expected[idx].sequence);
		CHECK_EQ(Bytes(data, data + reader.data_size), expected[idx].data);
		idx += 1;
	}
	CHECK_EQ(idx, expected.size());
	CHECK(!reader.next_kmer(kmer, data));
	CHECK(kmer == nullptr);
	CHECK(data == nullptr);
}

TEST_CASE("reader: next_kmer enumerates every kmer and its data") {
	TempDir dir;
	const uint8_t encoding[4] = {2, 0, 3, 1};
	std::string name = dir.file("mixed.kff");
	std::vector<Kmer> expected = write_mixed_file(name, encoding);
	check_next_kmer(name, expected, encoding);
}

TEST_CASE("reader: next_kmer reads the last block of a file without footer") {
	TempDir dir;
	const uint8_t encoding[4] = {2, 0, 3, 1};
	std::string name = dir.file("no_footer.kff");
	std::vector<Kmer> expected = write_mixed_file(name, encoding, false);
	Kff_file file(name, "r");
	CHECK(file.footer == nullptr);
	check_next_kmer(name, expected, encoding);

	// Smallest case: one block of 3 kmers
	{
		Kff_file small(dir.file("small.kff"), "w");
		small.set_indexation(false);
		Section_GV sgv(&small);
		sgv.write_var("k", 5);
		sgv.write_var("max", 10);
		sgv.write_var("data_size", 0);
		sgv.close();
		Section_Raw sr(&small);
		Bytes seq = encode("ACGTACG");
		sr.write_compacted_sequence(seq.data(), 7, nullptr);
		sr.close();
		small.close();
	}
	check_next_kmer(dir.file("small.kff"), {{"ACGTA", {}, 5}, {"CGTAC", {}, 5}, {"GTACG", {}, 5}}, DEFAULT_ENCODING);
}

TEST_CASE("reader: next_block returns whole blocks") {
	TempDir dir;
	std::string name = dir.file("blocks.kff");
	Random rnd(31);
	std::vector<Block> blocks;
	{
		Kff_file file(name, "w");
		Section_GV sgv(&file);
		sgv.write_var("k", 13);
		sgv.write_var("max", 50);
		sgv.write_var("data_size", 2);
		sgv.close();
		Section_Raw sr(&file);
		for (int i = 0; i < 40; i++) {
			blocks.push_back(random_block(rnd, 13, rnd.between(1, 50), 2));
			Bytes seq = encode(blocks.back().sequence);
			sr.write_compacted_sequence(seq.data(), blocks.back().sequence.size(), blocks.back().data.data());
		}
		sr.close();
		file.close();
	}
	Kff_reader reader(name);
	CHECK_EQ(reader.get_var("max"), (uint64_t)50);
	CHECK_EQ(reader.get_var("data_size"), (uint64_t)2);
	Bytes seq_buffer(20), data_buffer(100);
	uint8_t * seq = seq_buffer.data();
	uint8_t * data = data_buffer.data();
	for (const Block & block : blocks) {
		uint64_t nb_kmers = reader.next_block(seq, data);
		CHECK_EQ(nb_kmers, block.sequence.size() - 12);
		CHECK_EQ(decode(seq, block.sequence.size()), block.sequence);
		CHECK_EQ(Bytes(data, data + block.data.size()), block.data);
	}
	CHECK(!reader.has_next());
	CHECK_EQ(reader.next_block(seq, data), (uint64_t)0);
	CHECK(seq == nullptr);
}

TEST_CASE("reader: next_block returns the rest of a block started by next_kmer") {
	TempDir dir;
	const uint8_t encoding[4] = {2, 0, 3, 1};
	for (bool indexed : {true, false}) {
		std::string name = dir.file(indexed ? "mix_indexed.kff" : "mix.kff");
		std::vector<Kmer> expected = write_mixed_file(name, encoding, indexed);
		Kff_reader reader(name);
		Random rnd(34);
		size_t idx = 0;
		Bytes seq_buffer, data_buffer;
		while (reader.has_next()) {
			const uint64_t k = reader.k;
			const uint64_t data_size = reader.data_size;
			if (rnd.between(0, 2) == 0) {
				// Buffers sized for the variables of the section read (filled with garbage)
				seq_buffer.assign((k + reader.max - 1 + 3) / 4, 0xFF);
				data_buffer.assign(reader.max * data_size + 1, 0xFF);
				uint8_t * seq = seq_buffer.data();
				uint8_t * data = data_buffer.data();
				const uint64_t nb_kmers = reader.next_block(seq, data);
				CHECK(nb_kmers > 0);
				const std::string sequence = decode(seq, k + nb_kmers - 1, encoding);
				// The padding bits of the first byte are 0
				const uint64_t padding = (4 - (k + nb_kmers - 1) % 4) % 4;
				if (padding > 0)
					CHECK_EQ(seq[0] >> (8 - 2 * padding), 0);
				for (uint64_t i = 0; i < nb_kmers; i++, idx++) {
					CHECK(idx < expected.size());
					CHECK_EQ(sequence.substr(i, k), expected[idx].sequence);
					CHECK_EQ(Bytes(data + i * data_size, data + (i + 1) * data_size), expected[idx].data);
				}
			} else {
				uint8_t * kmer = nullptr;
				uint8_t * data = nullptr;
				CHECK(reader.next_kmer(kmer, data));
				CHECK(idx < expected.size());
				CHECK_EQ(decode(kmer, k, encoding), expected[idx].sequence);
				CHECK_EQ(Bytes(data, data + data_size), expected[idx].data);
				idx += 1;
			}
		}
		CHECK_EQ(idx, expected.size());
	}
}

TEST_CASE("reader: file without kmer") {
	TempDir dir;
	std::string name = dir.file("nokmer.kff");
	{
		Kff_file file(name, "w");
		Section_GV sgv(&file);
		sgv.write_var("k", 13);
		sgv.close();
		file.close();
	}
	Kff_reader reader(name);
	CHECK(!reader.has_next());
	uint8_t * kmer = nullptr;
	uint8_t * data = nullptr;
	CHECK(!reader.next_kmer(kmer, data));
}

static_assert(!std::is_copy_constructible<Kff_reader>::value, "a reader owns its file: no copy");
static_assert(!std::is_copy_assignable<Kff_reader>::value, "a reader owns its file: no copy");
static_assert(std::is_nothrow_move_constructible<Kff_reader>::value, "a reader can be moved");
static_assert(std::is_nothrow_move_assignable<Kff_reader>::value, "a reader can be moved");

TEST_CASE("reader: a reader moved during the enumeration continues where it was") {
	TempDir dir;
	const uint8_t encoding[4] = {2, 0, 3, 1};
	std::string name = dir.file("moved.kff");
	std::vector<Kmer> expected = write_mixed_file(name, encoding);

	Kff_reader first = Kff_reader(name);
	uint8_t * kmer = nullptr;
	uint8_t * data = nullptr;
	size_t idx = 0;
	// Part of the kmers with the first reader, the rest with readers it is moved into
	for (; idx < 30; idx++) {
		CHECK(first.next_kmer(kmer, data));
		CHECK_EQ(decode(kmer, first.k, encoding), expected[idx].sequence);
	}
	Kff_reader second(std::move(first));
	for (; idx < 100; idx++) {
		CHECK(second.next_kmer(kmer, data));
		CHECK_EQ(decode(kmer, second.k, encoding), expected[idx].sequence);
	}
	Kff_reader third(dir.file("moved.kff"));
	third = std::move(second);
	while (third.next_kmer(kmer, data)) {
		CHECK(idx < expected.size());
		CHECK_EQ(decode(kmer, third.k, encoding), expected[idx].sequence);
		CHECK_EQ(Bytes(data, data + third.data_size), expected[idx].data);
		idx += 1;
	}
	CHECK_EQ(idx, expected.size());
	// The readers moved from only need to be destroyed
	CHECK(first.file == nullptr);
}

TEST_CASE("reader: next_block needs the arrays of the caller") {
	TempDir dir;
	const uint8_t encoding[4] = {2, 0, 3, 1};
	std::string name = dir.file("arrays.kff");
	write_mixed_file(name, encoding);
	Kff_reader reader(name);
	CHECK(reader.data_size > 0);
	uint8_t * sequence = nullptr;
	uint8_t * data = nullptr;
	CHECK_THROWS_AS(reader.next_block(sequence, data), kff::UsageError);
	Bytes seq_buffer(100);
	sequence = seq_buffer.data();
	CHECK_THROWS_AS(reader.next_block(sequence, data), kff::UsageError);
	// Nothing was read: the first block is still the next one
	Bytes data_buffer(100);
	data = data_buffer.data();
	CHECK(reader.next_block(sequence, data) > 0);
	// Without data, data can be nullptr: the second section has data_size = 0
	while (reader.has_next() and reader.data_size > 0)
		reader.next_block(sequence, data);
	CHECK(reader.has_next());
	CHECK_EQ(reader.data_size, (uint64_t)0);
	uint8_t * no_data = nullptr;
	CHECK(reader.next_block(sequence, no_data) > 0);
}

TEST_CASE("reader: variables of a file without block, as in version 1.1") {
	TempDir dir;
	std::string name = dir.file("variables_only.kff");
	{
		Kff_file file(name, "w");
		Section_GV sgv(&file);
		sgv.write_var("k", 13);
		sgv.write_var("max", 40);
		sgv.write_var("data_size", 2);
		sgv.close();
		file.close();
	}
	Kff_reader reader(name);
	CHECK(!reader.has_next());
	CHECK_EQ(reader.k, (uint64_t)13);
	CHECK_EQ(reader.max, (uint64_t)40);
	CHECK_EQ(reader.data_size, (uint64_t)2);
}

TEST_CASE("reader: a section of variables without data_size is read with data_size = 0") {
	// The specification requires data_size; version 1.1 of the reader read these files so
	TempDir dir;
	Random rnd(35);
	std::vector<Block> blocks;
	for (int i = 0; i < 5; i++)
		blocks.push_back(random_block(rnd, 5, rnd.between(1, 10), 0));
	Bytes bytes = header_bytes();
	bytes += variables_bytes({{"k", 5}, {"max", 10}});
	bytes += raw_section_bytes(blocks, 5, 10);
	bytes += Bytes{'K', 'F', 'F'};
	write_file(dir.file("no_data_size.kff"), bytes);

	Kff_reader reader(dir.file("no_data_size.kff"));
	CHECK_EQ(reader.data_size, (uint64_t)0);
	CHECK_EQ(reader.get_var("data_size"), (uint64_t)0);
	uint8_t * kmer = nullptr;
	uint8_t * data = nullptr;
	size_t nb_kmers = 0;
	for (const Block & block : blocks)
		for (size_t i = 0; i + 5 <= block.sequence.size(); i++) {
			CHECK(reader.next_kmer(kmer, data));
			CHECK_EQ(decode(kmer, 5), block.sequence.substr(i, 5));
			nb_kmers += 1;
		}
	CHECK(!reader.next_kmer(kmer, data));
	CHECK(nb_kmers > 0);
	// The low level API requires data_size
	Kff_file file(dir.file("no_data_size.kff"), "r");
	Section_GV sgv(&file);
	CHECK_THROWS_AS(Section_Raw section(&file), kff::FormatError);
}
