/**
 * Prints the kmers of a KFF file and their data, one kmer per line, with the high level reader
 * (Kff_reader::next_kmer).
 *
 *   kff_read_kmers in.kff
 */
#include <cstdint>
#include <iostream>
#include <string>

#include "kff_io.hpp"

/* Sequence of size nucleotides (2 bits per nucleotide, right aligned) to text, with the encoding of
 * the file (2-bit values of A, C, G and T) */
static std::string decode(const uint8_t * bytes, uint64_t size, const uint8_t * encoding) {
	char letters[4];
	letters[encoding[0]] = 'A';
	letters[encoding[1]] = 'C';
	letters[encoding[2]] = 'G';
	letters[encoding[3]] = 'T';
	const uint64_t padding = (4 - size % 4) % 4;
	std::string text(size, ' ');
	for (uint64_t i = 0; i < size; i++) {
		const uint64_t position = padding + i;
		text[i] = letters[(bytes[position / 4] >> (2 * (3 - position % 4))) & 3];
	}
	return text;
}

int main(int argc, char * argv[]) {
	if (argc != 2) {
		std::cerr << "usage: " << argv[0] << " in.kff" << std::endl;
		return 1;
	}

	try {
		Kff_reader reader(argv[1]);
		const uint8_t * encoding = reader.get_encoding();

		uint8_t * kmer;
		uint8_t * data;
		while (reader.next_kmer(kmer, data)) {
			// reader.k and reader.data_size are those of the section of the kmer
			std::cout << decode(kmer, reader.k, encoding);
			for (uint64_t i = 0; i < reader.data_size; i++)
				std::cout << " " << (unsigned)data[i];
			std::cout << "\n";
		}
	} catch (const kff::Error & error) {
		std::cerr << "error: " << error.what() << std::endl;
		return 1;
	}
	return 0;
}
