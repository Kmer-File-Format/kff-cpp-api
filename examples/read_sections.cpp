/**
 * Describes a KFF file with the low level API: its header, its metadata, its index, then each
 * section with its variables or its blocks.
 *
 *   kff_read_sections in.kff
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
		// The header, the footer and the index are read when the file is opened
		Kff_file file(argv[1], "r");
		std::cout << "format " << (unsigned)file.major_version << "." << (unsigned)file.minor_version
		          << ", unique kmers: " << file.uniqueness << ", canonical kmers: " << file.canonicity << "\n";

		// Metadata: read before the first section (otherwise they are skipped)
		std::vector<uint8_t> metadata(file.metadata_size);
		file.read_metadata(metadata.data());
		std::cout << "metadata: " << std::string(metadata.begin(), metadata.end()) << "\n";

		if (file.footer != nullptr)
			std::cout << "first index section at byte " << file.footer->vars.at("first_index") << "\n";

		// The sections, until the final signature
		while (file.tellp() < file.end_position) {
			const char type = file.read_section_type();
			if (type == 'v') {
				Section_GV section(&file);
				std::cout << "section v:";
				for (const auto & variable : section.vars)
					std::cout << " " << variable.first << "=" << variable.second;
				std::cout << "\n";
				section.close();
			} else if (type == 'i') {
				Section_Index section(&file);
				std::cout << "section i: " << section.index.size() << " sections\n";
				section.close();
			} else if (type == 'r') {
				Section_Raw section(&file);
				std::cout << "section r: " << section.nb_blocks << " blocks\n";
				// Arrays for the largest block of the section
				std::vector<uint8_t> sequence((section.k + section.max - 1 + 3) / 4);
				std::vector<uint8_t> data(section.max * section.data_size);
				for (uint64_t block = 0; block < section.nb_blocks; block++) {
					const uint64_t nb_kmers = section.read_compacted_sequence(sequence.data(), data.data());
					std::cout << "  " << nb_kmers << " kmers: "
					          << decode(sequence.data(), nb_kmers + section.k - 1, file.encoding) << "\n";
				}
				section.close();
			} else if (type == 'm') {
				Section_Minimizer section(&file);
				std::cout << "section m: minimizer " << decode(section.minimizer, section.m, file.encoding)
				          << ", " << section.nb_blocks << " blocks\n";
				std::vector<uint8_t> sequence((section.k + section.max - 1 + 3) / 4);
				std::vector<uint8_t> data(section.max * section.data_size);
				for (uint64_t block = 0; block < section.nb_blocks; block++) {
					// Sequence without its minimizer, and the position where it goes
					uint64_t position = 0;
					const uint64_t nb_kmers = section.read_compacted_sequence_without_mini(sequence.data(), data.data(), position);
					const std::string text = decode(sequence.data(), nb_kmers + section.k - 1 - section.m, file.encoding);
					std::cout << "  " << nb_kmers << " kmers: " << text.substr(0, position) << "["
					          << decode(section.minimizer, section.m, file.encoding) << "]" << text.substr(position) << "\n";
				}
				section.close();
			} else {
				std::cerr << "unknown section type at byte " << file.tellp() << std::endl;
				return 1;
			}
		}
	} catch (const kff::Error & error) {
		std::cerr << "error: " << error.what() << std::endl;
		return 1;
	}
	return 0;
}
