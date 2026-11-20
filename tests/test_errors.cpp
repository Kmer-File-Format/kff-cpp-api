/**
 * Errors: every error is an exception derived from kff::Error, of the type matching its cause
 * (FormatError, IoError, UsageError), with the name of the file in its message. The library
 * writes nothing on the standard outputs, except the destructor of Kff_file when the closing it
 * does fails.
 */
#include <sstream>
#include <type_traits>

#include "framework.hpp"
#include "helpers.hpp"

using namespace kfftest;

static_assert(std::is_base_of<std::runtime_error, kff::Error>::value, "kff::Error is a std::runtime_error");
static_assert(std::is_base_of<kff::Error, kff::FormatError>::value, "FormatError is a kff::Error");
static_assert(std::is_base_of<kff::Error, kff::IoError>::value, "IoError is a kff::Error");
static_assert(std::is_base_of<kff::Error, kff::UsageError>::value, "UsageError is a kff::Error");

namespace {

/** Captures what is written on std::cout and std::cerr during its life */
class CapturedOutputs {
public:
	std::ostringstream out, err;
	CapturedOutputs() : old_out(std::cout.rdbuf(out.rdbuf())), old_err(std::cerr.rdbuf(err.rdbuf())) {}
	~CapturedOutputs() {
		std::cout.rdbuf(old_out);
		std::cerr.rdbuf(old_err);
	}
private:
	std::streambuf * old_out;
	std::streambuf * old_err;
};

/** Message of the exception of type E thrown by f, "" if f does not throw it */
template <typename E, typename F>
std::string message_of(F f) {
	try {
		f();
	} catch (const E & e) {
		return e.what();
	}
	return "";
}

bool starts_with(const std::string & s, const std::string & prefix) {
	return s.compare(0, prefix.size(), prefix) == 0;
}

/** File: header, a 'v' section with the given variables, the given bytes, and the signature */
std::string file_with(const TempDir & dir, const std::string & name,
                      const std::vector<std::pair<std::string, uint64_t>> & sorted_vars, const Bytes & sections) {
	Bytes bytes = header_bytes();
	bytes += variables_bytes(sorted_vars);
	bytes += sections;
	bytes += Bytes{'K', 'F', 'F'};
	write_file(dir.file(name), bytes);
	return dir.file(name);
}

} // namespace

TEST_CASE("errors: the messages start with the name of the file and nothing is printed") {
	TempDir dir;
	const std::string name = dir.file("absent.kff");
	CapturedOutputs outputs;
	std::string message = message_of<kff::IoError>([&] { Kff_file file(name, "r"); });
	CHECK(starts_with(message, name + ": "));
	message = message_of<kff::UsageError>([&] { Kff_file file(dir.file("mode.kff"), "x"); });
	CHECK(starts_with(message, dir.file("mode.kff") + ": "));
	CHECK_EQ(outputs.out.str(), std::string());
	CHECK_EQ(outputs.err.str(), std::string());
}

TEST_CASE("errors: wrong opening mode") {
	TempDir dir;
	CHECK_THROWS_AS(Kff_file(dir.file("a.kff"), "x"), kff::UsageError);
	CHECK_THROWS_AS(Kff_file(dir.file("a.kff"), ""), kff::UsageError);
	CHECK(!fs::exists(dir.file("a.kff")));
}

TEST_CASE("errors: reading a file opened for writing and writing a file opened for reading") {
	TempDir dir;
	const std::string name = dir.file("modes.kff");
	{
		Kff_file file(name, "w");
		uint8_t byte = 0;
		CHECK_THROWS_AS(file.read(&byte, 1), kff::UsageError);
		file.close();
		// Closed file
		CHECK_THROWS_AS(file.write(&byte, 1), kff::UsageError);
		CHECK_THROWS_AS(file.read(&byte, 1), kff::UsageError);
	}
	Kff_file file(name, "r");
	uint8_t byte = 0;
	CHECK_THROWS_AS(file.write(&byte, 1), kff::UsageError);
	CHECK_THROWS_AS(file.write_at(&byte, 1, 0), kff::UsageError);
	CHECK_THROWS_AS(file.write_metadata(1, &byte), kff::UsageError);
	CHECK_THROWS_AS(file.write_encoding(0, 1, 2, 3), kff::UsageError);
}

TEST_CASE("errors: metadata written after a section or twice") {
	TempDir dir;
	Kff_file file(dir.file("meta.kff"), "w");
	const uint8_t meta[2] = {1, 2};
	file.write_metadata(2, meta);
	CHECK_THROWS_AS(file.write_metadata(2, meta), kff::UsageError);

	Kff_file other(dir.file("meta2.kff"), "w");
	Section_GV sgv(&other);
	sgv.close();
	CHECK_THROWS_AS(other.write_metadata(2, meta), kff::UsageError);
	other.close();
	file.close();
}

TEST_CASE("errors: writing after the end of the file") {
	TempDir dir;
	Kff_file file(dir.file("after.kff"), "w");
	const uint8_t byte = 0;
	CHECK_THROWS_AS(file.write_at(&byte, 1, 9), kff::UsageError);
	file.write_at(&byte, 1, 8);  // just at the end: allowed
	file.close(false);
}

TEST_CASE("errors: jumps out of the file") {
	TempDir dir;
	const std::string name = dir.file("jumps.kff");
	{
		Kff_file file(name, "w");
		CHECK_THROWS_AS(file.jump_to(100), kff::UsageError);
		CHECK_THROWS_AS(file.jump(-100), kff::UsageError);
		file.close();
	}
	const uint64_t size = read_file(name).size();
	Kff_file file(name, "r");
	// In reading mode, the positions come from the file: an invalid file
	CHECK_THROWS_AS(file.jump_to(size + 1), kff::FormatError);
	CHECK_THROWS_AS(file.jump_to(size + 1, true), kff::FormatError);
	file.jump_to(0);
	CHECK_THROWS_AS(file.jump(-1), kff::FormatError);
	file.jump_to(size);  // the end itself is a valid position
	CHECK_EQ(file.tellp(), size);
}

TEST_CASE("errors: truncated files") {
	TempDir dir;
	write_file(dir.file("short.kff"), Bytes{'K', 'F'});
	CHECK_THROWS_AS(Kff_file(dir.file("short.kff"), "r"), kff::FormatError);
	write_file(dir.file("header.kff"), Bytes{'K', 'F', 'F', 1, 0});
	CHECK_THROWS_AS(Kff_file(dir.file("header.kff"), "r"), kff::FormatError);
	write_file(dir.file("empty.kff"), Bytes{});
	CHECK_THROWS_AS(Kff_file(dir.file("empty.kff"), "r"), kff::FormatError);
}

TEST_CASE("errors: a variable needed by a section is missing from the file") {
	TempDir dir;
	const Bytes raw = raw_section_bytes({}, 5, 5);
	const std::string name = file_with(dir, "no_data_size.kff", {{"k", 5}, {"max", 5}}, raw);
	Kff_file file(name, "r");
	Section_GV sgv(&file);
	const std::string message = message_of<kff::FormatError>([&] { Section_Raw section(&file); });
	CHECK(message.find("data_size") != std::string::npos);
}

TEST_CASE("errors: unknown section type") {
	TempDir dir;
	const std::string name = file_with(dir, "unknown.kff", {{"data_size", 1}, {"k", 5}, {"max", 5}}, Bytes{'x', 0, 0});
	{
		Kff_file file(name, "r");
		Section_GV sgv(&file);
		const std::string message = message_of<kff::FormatError>([&] { delete SectionBuilder::build(&file); });
		CHECK(message.find("'x'") != std::string::npos);
	}
	{
		CapturedOutputs outputs;
		CHECK_THROWS_AS(Kff_reader reader(name), kff::FormatError);
		CHECK_EQ(outputs.err.str(), std::string());
	}
}

TEST_CASE("errors: a section opened where there is another type of section") {
	TempDir dir;
	const Bytes raw = raw_section_bytes({}, 5, 5);
	const std::string name = file_with(dir, "types.kff", {{"data_size", 1}, {"k", 5}, {"max", 5}}, raw);
	Kff_file file(name, "r");
	CHECK_THROWS_AS(Section_Index index(&file), kff::FormatError);
	file.jump_to(first_section_position());
	CHECK_THROWS_AS(Section_Raw section(&file), kff::FormatError);  // no variable read yet
	file.jump_to(first_section_position());
	Section_GV sgv(&file);
	CHECK_THROWS_AS(Section_GV other(&file), kff::FormatError);
	CHECK_THROWS_AS(Section_Minimizer section(&file), kff::FormatError);
}

TEST_CASE("errors: an index section lists the same position twice") {
	TempDir dir;
	Bytes index = {'i'};
	index += big_endian(2, 8);
	index += Bytes{'r'};
	index += big_endian(10, 8);
	index += Bytes{'r'};
	index += big_endian(10, 8);
	index += big_endian(0, 8);
	const std::string name = file_with(dir, "index.kff", {{"k", 5}}, index);
	Kff_file file(name, "r");
	Section_GV sgv(&file);
	CHECK_THROWS_AS(Section_Index section(&file), kff::FormatError);
}

TEST_CASE("errors: undefined variable asked to the reader") {
	TempDir dir;
	const std::string name = dir.file("vars.kff");
	{
		Kff_file file(name, "w");
		Section_GV sgv(&file);
		sgv.write_var("k", 5);
		sgv.write_var("max", 5);
		sgv.write_var("data_size", 0);
		sgv.close();
		Section_Raw sr(&file);
		const Bytes seq = encode("ACGTA");
		sr.write_compacted_sequence(const_cast<uint8_t *>(seq.data()), 5, nullptr);
		sr.close();
		file.close();
	}
	// The reader stops before the first block: the variables of its section are defined
	Kff_reader reader(name);
	CHECK(reader.has_var("k"));
	CHECK(!reader.has_var("m"));
	CHECK_EQ(reader.get_var("max"), (uint64_t)5);
	CHECK_THROWS_AS(reader.get_var("m"), kff::UsageError);
}

TEST_CASE("errors: a file that cannot be created is reported by close()") {
	TempDir dir;
	const std::string name = dir.file("absent_directory/file.kff");
	Kff_file file(name, "w");
	Section_GV sgv(&file);
	sgv.write_var("k", 5);
	sgv.close();
	CapturedOutputs outputs;
	CHECK_THROWS_AS(file.close(), kff::IoError);
	// The object is closed: nothing is written a second time, nothing is reported again
	file.close();
	CHECK_THROWS_AS(file.write_metadata(0, nullptr), kff::UsageError);
	CHECK_EQ(outputs.err.str(), std::string());
}

TEST_CASE("errors: the destructor reports the error of its closing on stderr") {
	TempDir dir;
	const std::string name = dir.file("absent_directory/file.kff");
	CapturedOutputs outputs;
	{
		Kff_file file(name, "w");
	}
	CHECK(outputs.err.str().find(name) != std::string::npos);
	CHECK(outputs.err.str().find("cannot create the file") != std::string::npos);
}

/** File with the variables of a section: k, max, data_size and m */
static void declare(Kff_file & file, uint64_t k, uint64_t max, uint64_t data_size, uint64_t m = 0) {
	Section_GV sgv(&file);
	sgv.write_var("k", k);
	sgv.write_var("max", max);
	sgv.write_var("data_size", data_size);
	if (m > 0)
		sgv.write_var("m", m);
	sgv.close();
}

TEST_CASE("errors: invalid blocks given to a raw section are rejected before any writing") {
	TempDir dir;
	const std::string name = dir.file("raw.kff");
	Random rnd(70);
	const Bytes data = rnd.bytes(300);
	std::vector<std::string> written;
	{
		Kff_file file(name, "w");
		declare(file, 5, 10, 1);
		Section_Raw sr(&file);
		auto write = [&](const std::string & sequence) {
			Bytes seq = encode(sequence);
			sr.write_compacted_sequence(seq.data(), sequence.size(), const_cast<uint8_t *>(data.data()));
			written.push_back(sequence);
		};
		CHECK_THROWS_AS(write("ACGT"), kff::UsageError);            // shorter than k
		CHECK_THROWS_AS(write(""), kff::UsageError);
		CHECK_THROWS_AS(write(rnd.sequence(15)), kff::UsageError);  // 11 kmers > max = 10
		write(rnd.sequence(14));                                     // 10 kmers
		write(rnd.sequence(5));                                      // 1 kmer
		sr.close();
		file.close();
	}
	Kff_file file(name, "r");
	Section_GV sgv(&file);
	Section_Raw sr(&file);
	CHECK_EQ(sr.nb_blocks, (uint64_t)written.size());
	Bytes seq(10), block_data(10);
	for (const std::string & sequence : written) {
		CHECK_EQ(sr.read_compacted_sequence(seq.data(), block_data.data()), (uint64_t)(sequence.size() - 4));
		CHECK_EQ(decode(seq, sequence.size()), sequence);
	}
}

TEST_CASE("errors: max kmers do not fit in the field when max is a power of 256") {
	TempDir dir;
	for (uint64_t max : {256, 65536}) {
		Kff_file file(dir.file("power.kff"), "w");
		declare(file, 5, max, 0);
		Section_Raw sr(&file);
		Random rnd(71);
		Bytes full = encode(rnd.sequence(max + 4));        // max kmers
		Bytes almost = encode(rnd.sequence(max + 3));      // max - 1 kmers
		CHECK_THROWS_AS(sr.write_compacted_sequence(full.data(), max + 4, nullptr), kff::UsageError);
		sr.write_compacted_sequence(almost.data(), max + 3, nullptr);
		sr.close();
		file.close(false);
	}
	// max = 255 and 257: max kmers fit
	for (uint64_t max : {255, 257}) {
		Kff_file file(dir.file("other.kff"), "w");
		declare(file, 5, max, 0);
		Section_Raw sr(&file);
		Bytes full = encode(Random(72).sequence(max + 4));
		sr.write_compacted_sequence(full.data(), max + 4, nullptr);
		sr.close();
		file.close(false);
	}
}

TEST_CASE("errors: invalid blocks given to a minimizer section are rejected") {
	TempDir dir;
	Kff_file file(dir.file("mini.kff"), "w");
	declare(file, 10, 20, 1, 4);
	Section_Minimizer sm(&file);
	Bytes mini = encode("ACGT");
	sm.write_minimizer(mini.data());
	Bytes data(100, 1);
	Random rnd(73);
	// Full sequences (with the minimizer): 14 nucleotides, minimizer at positions 0 to 10
	Bytes seq = encode(rnd.sequence(14));
	sm.write_compacted_sequence(seq.data(), 14, 10, data.data());
	CHECK_THROWS_AS(sm.write_compacted_sequence(seq.data(), 14, 11, data.data()), kff::UsageError);
	CHECK_THROWS_AS(sm.write_compacted_sequence(seq.data(), 9, 0, data.data()), kff::UsageError);
	Bytes long_seq = encode(rnd.sequence(30));  // 21 kmers > max = 20
	CHECK_THROWS_AS(sm.write_compacted_sequence(long_seq.data(), 30, 0, data.data()), kff::UsageError);
	// Sequences without the minimizer: 10 nucleotides, minimizer inserted at positions 0 to 10
	Bytes without = encode(rnd.sequence(10));
	sm.write_compacted_sequence_without_mini(without.data(), 10, 10, data.data());
	CHECK_THROWS_AS(sm.write_compacted_sequence_without_mini(without.data(), 10, 11, data.data()), kff::UsageError);
	CHECK_THROWS_AS(sm.write_compacted_sequence_without_mini(without.data(), 5, 0, data.data()), kff::UsageError);
	CHECK_EQ(sm.nb_blocks, (uint64_t)2);
	sm.close();
	file.close();
	Kff_reader reader(dir.file("mini.kff"));
	uint64_t nb_kmers = 0;
	uint8_t * kmer = nullptr;
	uint8_t * kmer_data = nullptr;
	while (reader.next_kmer(kmer, kmer_data))
		nb_kmers += 1;
	CHECK_EQ(nb_kmers, (uint64_t)10);
}

TEST_CASE("errors: a variable name with a null character is rejected") {
	TempDir dir;
	Kff_file file(dir.file("names.kff"), "w");
	Section_GV sgv(&file);
	CHECK_THROWS_AS(sgv.write_var(std::string("a\0b", 3), 1), kff::UsageError);
	sgv.write_var("", 2);
	sgv.write_var("a", 1);
	sgv.close();
	file.close();
	Kff_file in(dir.file("names.kff"), "r");
	Section_GV in_sgv(&in);
	CHECK_EQ(in_sgv.vars.size(), (size_t)2);
	CHECK_EQ(in_sgv.vars.at(""), (uint64_t)2);
}
