# kff-cpp-api

C++ library to read and write files in the KFF format (k-mer file format), described in
[kff-reference](https://github.com/Kmer-File-Format/kff-reference).

Version 1.2 of the library, version 1.0 of the format. The changes are listed in
[CHANGELOG.md](CHANGELOG.md).

- [Build and install](#build-and-install)
- [Quick start](#quick-start)
- [What a KFF file contains](#what-a-kff-file-contains)
- [High level reader](#high-level-reader)
- [Low level API](#low-level-api)
- [Errors](#errors)
- [Versions and compatibility](#versions-and-compatibility)
- [Tests, examples and benchmarks](#tests-examples-and-benchmarks)

Every function of the library is documented in [kff_io.hpp](kff_io.hpp). The C++ code of this
page comes from the programs of [examples/](examples/), which are compiled and run by the tests.


## Build and install

The library is built with CMake (3.16 or newer) and a C++17 compiler. Its header `kff_io.hpp` only
needs C++11 in the projects that use it.

```bash
cmake -S . -B build              # Release build by default
cmake --build build -j
ctest --test-dir build           # unit tests, examples and check of this README
cmake --install build --prefix /usr/local
```

Options (`-DOPTION=ON/OFF`), ON by default when the library is the main project and OFF when it is
included with `add_subdirectory()`:
- `KFF_BUILD_TESTS`: unit tests (`build/tests/kff_tests`);
- `KFF_BUILD_EXAMPLES`: the programs of `examples/`;
- `KFF_BUILD_BENCHMARKS`: `reader_bench` and `api_bench`;
- `KFF_INSTALL`: install rules (library, header and CMake package).

`-DBUILD_SHARED_LIBS=ON` builds a shared library.

Use the installed library in another CMake project:

```cmake
find_package(kff 1.2 REQUIRED)
target_link_libraries(my_target PRIVATE kff::kff)
```

or include the sources with `add_subdirectory(kff-cpp-api)` and link to `kff` (or `kff::kff`).
The two files `kff_io.hpp` and `kff_io.cpp` can also be copied in a project and compiled with it
(`kff_io.cpp` needs C++17).


## Quick start

Print the kmers of a file and their data ([examples/read_kmers.cpp](examples/read_kmers.cpp)):

<!-- from examples/read_kmers.cpp -->
```cpp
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
```

Write a file of kmers of 10 nucleotides with 1 byte of data each
([examples/write_file.cpp](examples/write_file.cpp)):

<!-- from examples/write_file.cpp -->
```cpp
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
```

The library does not convert text sequences: the examples define `encode()` and `decode()`, see
below.


## What a KFF file contains

A KFF file is a header followed by sections:
- the **header**: version of the format, encoding of the nucleotides (2-bit values of A, C, G and
  T), two flags (each kmer is present once: uniqueness; a kmer and its reverse complement are not
  both present: canonicity) and free metadata;
- **'v' sections** declare variables (name, 64-bit value) used by the sections that follow. Each
  'v' section replaces the variables of the previous one. The sections of kmers need `k` (size of
  the kmers), `max` (largest number of kmers per block) and `data_size` (bytes of data per kmer),
  and `m` (size of the minimizers) for the minimizer sections;
- **'r' sections** (raw sequences) and **'m' sections** (minimizer sequences) store blocks of kmers.
  A block of n kmers (1 <= n <= max) is a sequence of n + k - 1 nucleotides, in which a kmer
  starts at each of the first n positions, and the n * data_size bytes of data of its kmers. In a
  minimizer section, all the blocks contain the same minimizer of m nucleotides, stored once at
  the beginning of the section;
- **'i' sections** (index) give the positions of the sections. By default, the library writes an
  index and a footer (a last 'v' section that locates the index) at the end of the file.

Sequences: 2 bits per nucleotide with the encoding of the file, the first nucleotide in the 2 high
bits of the first byte. They are right aligned: a sequence of s nucleotides takes (s + 3) / 4
bytes, and the 4 * bytes - s padding nucleotides are at the beginning of the first byte. For
example, with A=0 C=1 G=3 T=2, `ACTAA` (5 nucleotides) is `00000000 01100000` (3 padding
nucleotides, then A, then C T A A).

<!-- from examples/write_file.cpp -->
```cpp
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
```

Size of the arrays given to the library for the blocks of a section:

| Content | Bytes |
|---|---|
| sequence of a block, minimizer included | (k + max - 1 + 3) / 4 |
| sequence of a block without its minimizer | (k + max - 1 - m + 3) / 4 |
| data of a block | max * data_size |
| sequence and data in one array | (k + max - 1 + 3) / 4 + max * data_size |


## High level reader

`Kff_reader` enumerates the kmers of a file through all its sections:
- `next_kmer(kmer, data)` gives the next kmer and its data (see the quick start). The two arrays
  belong to the reader and are valid until its next call. It returns false at the end;
- `next_block(sequence, data)` copies the next block in arrays of the caller and returns its number
  of kmers (0 at the end). After calls to `next_kmer()`, it returns the rest of the current block;
- `has_next()` tells if a kmer remains. After it, `k`, `max` and `data_size` are those of the next
  kmer: they can change from a section to the next;
- `get_var(name)` and `has_var(name)` give the variables of the current section,
  `get_encoding()` the 2-bit values of A, C, G and T.

Reading block by block ([examples/read_blocks.cpp](examples/read_blocks.cpp)):

<!-- from examples/read_blocks.cpp -->
```cpp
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
```

Text of a sequence:

<!-- from examples/read_kmers.cpp -->
```cpp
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
```


## Low level API

`Kff_file` opens a file for reading (`"r"`) or writing (`"w"`). The sections are opened on it by
the constructors of `Section_GV` ('v'), `Section_Raw` ('r'), `Section_Minimizer` ('m') and
`Section_Index` ('i').

### Writing

The calls follow this order:
1. `Kff_file file(name, "w")`;
2. optional: `write_encoding()`, `set_uniqueness()`, `set_canonicity()`, then `write_metadata()`
   before the first section;
3. the sections. One section is open at a time: each one is closed by `close()` before the next
   one is opened. A `Section_GV` declares the variables needed by the sections of blocks that
   follow it;
4. `file.close()`: writes the index and the footer (unless `set_indexation(false)`) and the final
   signature.

The library checks the calls: a section opened while another one is open, a file closed while a
section is open, a block of more than `max` kmers or with a sequence shorter than `k`, a missing
variable... raise `kff::UsageError` before anything is written. If the `Kff_file` is destroyed
while a section is open (forgotten `close()`, exception), the unfinished file is deleted. Call
`file.close()` explicitly: the destructor closes a file left open, but can only report its errors
on stderr.

The end of the writing example, a minimizer section and the closing of the file:

<!-- from examples/write_file.cpp -->
```cpp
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
```

`Kff_file::write()` writes raw bytes: it is used to copy a whole section from another file, after
`register_position()` so that the section is in the index. `Section::copy()` copies a section
with the functions of the library.

### Reading

The constructor of `Kff_file` reads the header, the footer and the index. Then
`read_section_type()` gives the type of the next section, to open with the matching class, until
the position reaches `end_position` ([examples/read_sections.cpp](examples/read_sections.cpp)):

<!-- from examples/read_sections.cpp -->
```cpp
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
```

The blocks of a raw section:

<!-- from examples/read_sections.cpp -->
```cpp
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
```

A minimizer section reads its blocks with their minimizer (`read_compacted_sequence()`, as a raw
section) or without it, which is faster:

<!-- from examples/read_sections.cpp -->
```cpp
// Sequence without its minimizer, and the position where it goes
uint64_t position = 0;
const uint64_t nb_kmers = section.read_compacted_sequence_without_mini(sequence.data(), data.data(), position);
```

The minimizer of the section is in `section.minimizer` (m nucleotides). `jump_sequence()` skips a
block, `close()` skips the blocks not read, and `Kff_file::jump_next_section()` skips a whole
section of blocks.


## Errors

Every error is an exception derived from `kff::Error` (itself a `std::runtime_error`), whose
message starts with the name of the file:

| Exception | Cause |
|---|---|
| `kff::FormatError` | invalid content: not a KFF file, newer version of the format, invalid encoding, unknown section, block with more than `max` kmers, minimizer out of its sequence, truncated file... |
| `kff::IoError` | the system cannot open, create, read or write the file |
| `kff::UsageError` | use that the library does not allow: wrong mode, metadata after a section, invalid block given for writing, section left open, undefined variable asked to the reader... |

The library never stops the program and never prints anything, except the destructor of
`Kff_file`, which cannot throw: it reports on stderr the errors of the closing it does when
`close()` was not called. All the examples handle the errors the same way:

<!-- from examples/read_kmers.cpp -->
```cpp
} catch (const kff::Error & error) {
	std::cerr << "error: " << error.what() << std::endl;
	return 1;
}
```

A file that raised a `kff::FormatError` should not be read further, and a `Kff_reader` that raised
an exception refuses to go on (`kff::UsageError`).


## Versions and compatibility

Two versions are defined in `kff_io.hpp`:
- the version of the KFF format (`KFF_FORMAT_VERSION_MAJOR`, `KFF_FORMAT_VERSION_MINOR`): it is
  written in the header of the files, and the files of a higher version are not read. It only
  changes with the format. `KFF_VERSION_MAJOR` and `KFF_VERSION_MINOR` are its former names;
- the version of the library (`KFF_API_VERSION_MAJOR`, `KFF_API_VERSION_MINOR`): CMake reads it
  there for the version of the project and of the CMake package.

The files written by 1.2 are identical to those of 1.1. The code that uses 1.1 compiles with 1.2
(except on Windows if it used the type `uint`, no longer defined by `kff_io.hpp`), but the errors are now exceptions of the namespace `kff` instead of calls to `exit()` and C strings
(`const char *`): the code that caught them must catch `kff::Error`. The classes expose their data
members, so their layout can change between minor versions: the shared library is named after the
major and minor versions (`libkff.so.1.2`). See [CHANGELOG.md](CHANGELOG.md).


## Tests, examples and benchmarks

`ctest` runs:
- `kff_tests`: the unit tests (`tests/`). They build the bytes expected for each element of the
  format from the specification, read them back, and cover the reader, the index, the write
  buffer, the read cache, the errors and malformed files. They have no external dependency;
- `examples`: writes a file with `kff_write_file` and reads it with `kff_read_kmers`,
  `kff_read_blocks` and `kff_read_sections`;
- `readme_examples`: checks that the C++ code of this page comes from the examples.

With the sanitizers:

```bash
cmake -S . -B build-asan -DCMAKE_BUILD_TYPE=Debug -DCMAKE_CXX_FLAGS="-fsanitize=address,undefined"
cmake --build build-asan -j && ctest --test-dir build-asan
```

`benchmarks/api_bench` measures each layer of the library (enumeration of kmers and blocks, copy
of sections, minimizer removal).


## License

GNU Affero General Public License v3.0, see [LICENSE](LICENSE).
