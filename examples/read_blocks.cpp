/**
 * Prints the kmers of a KFF file and their data, one kmer per line, read block by block with the
 * high level reader (Kff_reader::next_block). Same output as kff_read_kmers.
 *
 *   kff_read_blocks in.kff
 */
#include <cstdint>
#include <iostream>
#include <string>
#include <vector>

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

		std::vector<uint8_t> sequence, data;
		while (reader.has_next()) {
			// After has_next(), k, max and data_size are those of the next block: the arrays are
			// sized for the largest block of its section
			sequence.resize((reader.k + reader.max - 1 + 3) / 4);
			data.resize(reader.max * reader.data_size);
			uint8_t * sequence_bytes = sequence.data();
			uint8_t * data_bytes = data.data();
			const uint64_t nb_kmers = reader.next_block(sequence_bytes, data_bytes);

			// The block has nb_kmers + k - 1 nucleotides: one kmer starts at each of the first
			// nb_kmers positions
			const std::string text = decode(sequence.data(), nb_kmers + reader.k - 1, encoding);
			for (uint64_t i = 0; i < nb_kmers; i++) {
				std::cout << text.substr(i, reader.k);
				for (uint64_t j = 0; j < reader.data_size; j++)
					std::cout << " " << (unsigned)data[i * reader.data_size + j];
				std::cout << "\n";
			}
		}
	} catch (const kff::Error & error) {
		std::cerr << "error: " << error.what() << std::endl;
		return 1;
	}
	return 0;
}
