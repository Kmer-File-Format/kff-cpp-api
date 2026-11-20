/**
 * Writes a KFF file with the low level API: a header, a section of variables, a section of raw
 * sequences and a section of minimizer sequences. The sequences are those of the examples of the
 * KFF specification.
 *
 *   kff_write_file out.kff
 */
#include <cstdint>
#include <iostream>
#include <string>
#include <vector>

#include "kff_io.hpp"

// 2-bit values of A, C, G and T in the file
static const uint8_t ENCODING[4] = {0, 1, 3, 2};

/* Text sequence (A, C, G, T) to 2 bits per nucleotide, right aligned: the padding bits are at the
 * beginning of the first byte */
static std::vector<uint8_t> encode(const std::string & sequence) {
	std::vector<uint8_t> bytes((sequence.size() + 3) / 4, 0);
	const size_t padding = (4 - sequence.size() % 4) % 4;
	for (size_t i = 0; i < sequence.size(); i++) {
		const size_t position = padding + i;
		const uint8_t value = ENCODING[std::string("ACGT").find(sequence[i])];
		bytes[position / 4] |= value << (2 * (3 - position % 4));
	}
	return bytes;
}

int main(int argc, char * argv[]) {
	if (argc != 2) {
		std::cerr << "usage: " << argv[0] << " out.kff" << std::endl;
		return 1;
	}

	try {
		Kff_file file(argv[1], "w");

		// Header: encoding of the nucleotides, flags and metadata (all optional)
		file.write_encoding(ENCODING[0], ENCODING[1], ENCODING[2], ENCODING[3]);
		file.set_uniqueness(true);
		const std::string metadata = "kff-cpp-api example";
		file.write_metadata(metadata.size(), (const uint8_t *)metadata.data());

		// Variables of the next sections: kmers of 10 nucleotides, up to 255 kmers per block,
		// 1 byte of data per kmer, minimizers of 8 nucleotides
		Section_GV variables(&file);
		variables.write_var("k", 10);
		variables.write_var("max", 255);
		variables.write_var("data_size", 1);
		variables.write_var("m", 8);
		variables.close();

		// Raw section: a block is a sequence of n + k - 1 nucleotides and the data of its n kmers
		Section_Raw raw(&file);
		const std::vector<uint8_t> sequence = encode("ACTAAACTGATT");  // 12 nucleotides, 3 kmers
		const uint8_t counts[] = {32, 47, 1};
		raw.write_compacted_sequence(sequence.data(), 12, counts);
		const std::vector<uint8_t> other = encode("AAACTGATCG");       // 10 nucleotides, 1 kmer
		const uint8_t other_count[] = {12};
		raw.write_compacted_sequence(other.data(), 10, other_count);
		raw.close();

		// Minimizer section: the minimizer is written once, each block gives its position
		Section_Minimizer minimizer_section(&file);
		const std::vector<uint8_t> minimizer = encode("AAACTGAT");
		minimizer_section.write_minimizer(minimizer.data());
		// Full sequence, the minimizer starts at position 3: ACT AAACTGAT T
		minimizer_section.write_compacted_sequence(sequence.data(), 12, 3, counts);
		// Sequence without its minimizer, to insert at position 0: AAACTGAT CG
		const std::vector<uint8_t> without_minimizer = encode("CG");
		minimizer_section.write_compacted_sequence_without_mini(without_minimizer.data(), 2, 0, other_count);
		minimizer_section.close();

		// Index of the sections, footer and final signature
		file.close();
	} catch (const kff::Error & error) {
		std::cerr << "error: " << error.what() << std::endl;
		return 1;
	}
	return 0;
}
