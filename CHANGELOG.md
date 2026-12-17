# Changelog

Versions of the library (kff-cpp-api). The version of the KFF format written in the files is 1.0
in all of them. Format of this file: [Keep a Changelog](https://keepachangelog.com).

## [1.2] - 2026-12-17

The files written are identical to those of 1.1. The code that uses 1.1 compiles with 1.2; the
code that handled the errors must be updated (see "Changed").

### Changed
- **Errors**: every error is an exception derived from `kff::Error` (a `std::runtime_error`):
  `kff::FormatError` (invalid file), `kff::IoError` (system), `kff::UsageError` (use not allowed).
  The library no longer calls `exit()`, no longer throws C strings (`const char *`),
  `std::invalid_argument` or `std::out_of_range`, and no longer prints on stderr, except the
  destructor of `Kff_file` (errors of the closing it does, and file discarded because of an open
  section). The messages start with the name of the file.
- `Kff_reader::get_var()` throws `kff::UsageError` for an undefined variable (it stopped the
  program); `Kff_reader::has_var()` tests a variable.
- `Kff_reader::next_block()` throws `kff::UsageError` when it is given null arrays (it wrote at
  address 0, as the former example of the README did).
- A section left open in writing mode is an error: opening another section or closing the file
  raises `kff::UsageError`, and a file destroyed with an open section is discarded (it was
  finished as if it was valid, with a section of 0 blocks).
- The values given to the writing functions are checked: sequence shorter than k, block of more
  than max kmers, minimizer out of its sequence, variable name with a null character raise
  `kff::UsageError` (they produced corrupted files).
- The variables of a section of blocks are checked (k and max at least 1, m at most k, values
  below 2^60): `kff::FormatError` in reading mode, `kff::UsageError` in writing mode.
- `Kff_reader` cannot be copied (two copies freed the same memory); it can be moved. After an
  exception of `has_next()`, `next_kmer()` or `next_block()`, it cannot be used anymore (its
  position in the file is unknown): these functions then throw `kff::UsageError`.
- `Kff_reader` reads a 'v' section that declares `max` without `data_size` with `data_size = 0`,
  as version 1.1 did by accident (the specification requires `data_size`); `k`, `max` and
  `data_size` keep the values of 1.1, including for a file without block.
- Positions and sizes are `uint64_t` and `int64_t` instead of `unsigned long` and `long` (same
  types on Linux; 32 bits on Windows, which limited the files to 4 GB).
- The writing functions take `const uint8_t *` inputs; the strings are passed by const reference;
  `Kff_file::tellp()` and `Kff_reader::get_var()` are const.
- `Section_Minimizer::m` is a `uint64_t` (it was a `uint8_t`).
- The shared library is named after the major and minor versions (`libkff.so.1.2`): the classes
  expose their members, so their layout changes between minor versions.
- The field widths are computed with integers instead of `ceil(log2(double))`: the widths in
  bytes are the same up to 2^56 (the bit counts differed from 2^49).

### Fixed
- `Kff_file::close()` did not close a file opened for reading: it stayed open until the
  destruction of the object, and on Windows a discarded file read again was not deleted.
- `Kff_reader::next_kmer()` lost the kmers of the last block of a file without footer (all but
  its first kmer).
- `Kff_reader::next_block()` after `next_kmer()` lost the rest of the current block and went on
  reading the next section as blocks; it now returns the rest of the block.
- `Kff_reader` failed on a file with metadata but without section.
- A file without index closed without section lacked the size of its metadata: the library could
  not read it back.
- A malformed file could make the library read or write out of the buffers (block of more than max
  kmers, minimizer out of its sequence), allocate a minimizer larger than the file, or loop forever
  (chain of index sections that loops); the values read are checked and raise `kff::FormatError`.
- Minimizers of more than 255 nucleotides were read and written with a wrong size.
- Closing a section twice, or using it after its close, dereferenced a null pointer.
- `Section_Raw::copy()` and `Section_Minimizer::copy()` copied `nb_blocks` blocks even when some were
  already read (they read past the section); they copy the blocks not read yet. They counted the
  blocks on 32 bits.
- A file discarded because of an open section stayed on the disk when its last writings failed
  (full disk).

### Added
- `examples/`: four programs (writing, high level reading by kmer and by block, low level
  reading) run by ctest. They replace `main.cpp`.
- The documentation of the whole interface in `kff_io.hpp`, and a README written from the
  examples, checked by a test (`readme_examples`).
- Tests of the errors, of malformed files and of the life cycle of the sections (87 cases).
- Continuous integration (GitHub Actions): Linux, macOS, Windows, warnings as errors, sanitizers,
  coverage.

### Removed
- The type `uint`, which `kff_io.hpp` defined on Windows only (`unsigned long`). The library no
  longer uses it: it is not standard C++, and macOS does not always define it, so 1.1 did not
  build there (issue #25). Code that used it must use `unsigned` or a type of `<cstdint>`.
- `main.cpp` and the `kff_example` program (see `examples/`).
- Members never used: `Section::buffer`, `Section::active_buffer`, `Section::max_buffer_size`,
  `Kff_file::index_discovery_ended`, and the declaration of `Kff_file::read_size_metadata()`
  (never defined).

## [1.1] - 2026-11-20

### Changed
- Faster reading and writing, with the same files: reading through a 64 KB cache, blocks written
  and read at once in the buffers, minimizers inserted and removed with 64-bit arithmetic, index
  sections read by chunks and skipped by `Kff_reader`.
- The version of the library (`KFF_API_VERSION_MAJOR`, `KFF_API_VERSION_MINOR`) is separate from
  the version of the format (`KFF_FORMAT_VERSION_MAJOR`, `KFF_FORMAT_VERSION_MINOR`).
- CMake: Release build by default, optional example and benchmarks, install rules, versioned
  shared library and CMake package (`find_package(kff)`, `kff::kff`).

### Fixed
- 8-byte big-endian values stored on 32-bit platforms.
- The encoding is checked even when `NDEBUG` is defined.
- Reading of files without footer, memory freed when the constructor of `Kff_file` throws,
  sections without block freed by `Kff_reader`, a variable written twice counted once, field
  widths kept by the move assignment of `Section_Minimizer`.

### Added
- Unit tests built from the specification (`ctest`), and the `api_bench` benchmark.

## [1.0] - 2025-03-21

Version of the library before the versions were numbered separately from the format.
