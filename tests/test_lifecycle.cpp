/**
 * Life cycle of the sections in writing mode: one section is open at a time, it must be closed
 * before the next section and before the end of the file. A section left open is an error, and a
 * file destroyed with an open section is discarded instead of being finished as if it was valid.
 */
#include <stdexcept>

#include "framework.hpp"
#include "helpers.hpp"

using namespace kfftest;

namespace {

void declare(Kff_file & file) {
	Section_GV sgv(&file);
	sgv.write_var("k", 5);
	sgv.write_var("max", 10);
	sgv.write_var("data_size", 1);
	sgv.close();
}

/** Writes a block of nb_kmers kmers in the section */
void write_block(Section_Raw & section, uint64_t nb_kmers) {
	Random rnd(80 + nb_kmers);
	const Block block = random_block(rnd, 5, nb_kmers, 1);
	Bytes seq = encode(block.sequence);
	section.write_compacted_sequence(seq.data(), block.sequence.size(), block.data.data());
}

uint64_t count_kmers(const std::string & name) {
	Kff_reader reader(name);
	uint64_t nb_kmers = 0;
	uint8_t * kmer = nullptr;
	uint8_t * data = nullptr;
	while (reader.next_kmer(kmer, data))
		nb_kmers += 1;
	return nb_kmers;
}

} // namespace

TEST_CASE("lifecycle: a section cannot be opened while another one is open") {
	TempDir dir;
	const std::string name = dir.file("two.kff");
	{
		Kff_file file(name, "w");
		declare(file);
		Section_Raw sr(&file);
		write_block(sr, 3);
		CHECK_THROWS_AS(Section_GV sgv(&file), kff::UsageError);
		CHECK_THROWS_AS(Section_Raw other(&file), kff::UsageError);
		write_block(sr, 2);  // the open section is not disturbed
		sr.close();
		Section_Raw next(&file);
		write_block(next, 4);
		next.close();
		file.close();
	}
	CHECK_EQ(count_kmers(name), (uint64_t)9);
}

TEST_CASE("lifecycle: the file cannot be closed while a section is open") {
	TempDir dir;
	const std::string name = dir.file("open.kff");
	{
		Kff_file file(name, "w");
		declare(file);
		Section_Raw sr(&file);
		write_block(sr, 3);
		CHECK_THROWS_AS(file.close(), kff::UsageError);
		// Nothing was written: the section and the file can still be closed
		CHECK(!fs::exists(name));
		write_block(sr, 1);
		sr.close();
		file.close();
	}
	CHECK_EQ(count_kmers(name), (uint64_t)4);
}

TEST_CASE("lifecycle: a section can be closed twice, not used after its close") {
	TempDir dir;
	const std::string once = dir.file("once.kff");
	const std::string twice = dir.file("twice.kff");
	for (const std::string & name : {once, twice}) {
		Kff_file file(name, "w");
		declare(file);
		Section_Raw sr(&file);
		write_block(sr, 3);
		sr.close();
		if (name == twice) {
			sr.close();
			CHECK_THROWS_AS(write_block(sr, 2), kff::UsageError);
		}
		file.close();
	}
	CHECK(read_file(once) == read_file(twice));

	Kff_file file(once, "r");
	Section_GV sgv(&file);
	sgv.close();
	sgv.close();
	Section_Raw sr(&file);
	sr.close();
	sr.close();
	Bytes seq(10), data(10);
	CHECK_THROWS_AS(sr.read_compacted_sequence(seq.data(), data.data()), kff::UsageError);
	CHECK_THROWS_AS(sr.read_compacted_sequence(seq.data()), kff::UsageError);
	CHECK_THROWS_AS(sr.jump_sequence(), kff::UsageError);
}

TEST_CASE("lifecycle: a file destroyed with an open section is discarded") {
	TempDir dir;
	// Small file, still in memory: it is not created
	{
		const std::string name = dir.file("small.kff");
		CapturedOutputs outputs;
		{
			Kff_file file(name, "w");
			declare(file);
			Section_Raw sr(&file);
			write_block(sr, 3);
		}
		CHECK(!fs::exists(name));
		CHECK(outputs.err.str().find("a section was not closed") != std::string::npos);
	}
	// Large file, partly written on the disk: it is deleted
	{
		const std::string name = dir.file("large.kff");
		CapturedOutputs outputs;
		{
			Kff_file file(name, "w");
			declare(file);
			Section_Raw sr(&file);
			for (int i = 0; i < 300000; i++)
				write_block(sr, 10);
			CHECK(fs::exists(name));
		}
		CHECK(!fs::exists(name));
	}
	// Section left open by an exception: the file is discarded, the exception reports the error
	{
		const std::string name = dir.file("exception.kff");
		CapturedOutputs outputs;
		try {
			Kff_file file(name, "w");
			declare(file);
			Section_Raw sr(&file);
			write_block(sr, 3);
			throw std::runtime_error("error of the caller");
		} catch (const std::runtime_error &) {
		}
		CHECK(!fs::exists(name));
		CHECK_EQ(outputs.err.str(), std::string());
	}
}

TEST_CASE("lifecycle: a file discarded with close(false) can have an open section") {
	TempDir dir;
	const std::string name = dir.file("discarded.kff");
	CapturedOutputs outputs;
	{
		Kff_file file(name, "w");
		declare(file);
		Section_Raw sr(&file);
		write_block(sr, 3);
		file.close(false);
	}
	CHECK(!fs::exists(name));
	CHECK_EQ(outputs.err.str(), std::string());
}

TEST_CASE("lifecycle: a section that cannot be opened does not stay open") {
	TempDir dir;
	const std::string name = dir.file("failed.kff");
	{
		Kff_file file(name, "w");
		CHECK_THROWS_AS(Section_Raw sr(&file), kff::UsageError);  // variables not declared
		declare(file);
		Section_Raw sr(&file);
		write_block(sr, 2);
		sr.close();
		file.close();
	}
	CHECK_EQ(count_kmers(name), (uint64_t)2);
}

#if defined(__unix__) || defined(__APPLE__)
#include <csignal>
#include <sys/resource.h>

TEST_CASE("lifecycle: a discarded file is deleted even when its writing fails") {
	// Files limited to 300 KB, as a full disk: the saving of the buffer (1 MB) fails
	TempDir dir;
	const std::string name = dir.file("full.kff");
	struct rlimit previous;
	getrlimit(RLIMIT_FSIZE, &previous);
	void (*previous_handler)(int) = std::signal(SIGXFSZ, SIG_IGN);
	struct rlimit limited = previous;
	limited.rlim_cur = 300 * 1024;
	setrlimit(RLIMIT_FSIZE, &limited);
	bool io_error = false;
	{
		CapturedOutputs outputs;
		try {
			Kff_file file(name, "w");
			declare(file);
			Section_Raw sr(&file);
			for (int i = 0; i < 200000; i++)
				write_block(sr, 10);
		} catch (const kff::IoError &) {
			io_error = true;
		}
		// The exception reports the error: the destructor prints nothing
		CHECK_EQ(outputs.err.str(), std::string());
	}
	setrlimit(RLIMIT_FSIZE, &previous);
	std::signal(SIGXFSZ, previous_handler);
	CHECK(io_error);
	CHECK(!fs::exists(name));
}
#endif
