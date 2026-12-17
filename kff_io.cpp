#include <cassert>
#include <cerrno>
#include <cstdint>
#include <cstring>
#include <exception>
#include <iostream>
#include <sstream>
#include <stdexcept>

#include <algorithm>
#include <map>
#include <memory>
#include <set>
#include <vector>

#include "kff_io.hpp"

using namespace std;


// ----- Errors -----

// The functions that throw are kept out of the functions that check: the checks of the reading and
// writing of the blocks stay small
#if defined(__GNUC__)
#define KFF_COLD __attribute__((noinline, cold))
#else
#define KFF_COLD
#endif

// The small functions of the reading and writing of the blocks are always inlined: "inline" alone
// is a hint that the compiler did not follow anymore when this file grew (copy_bytes was called,
// writings 10% slower)
#if defined(__GNUC__)
#define KFF_ALWAYS_INLINE inline __attribute__((always_inline))
#elif defined(_MSC_VER)
#define KFF_ALWAYS_INLINE __forceinline
#else
#define KFF_ALWAYS_INLINE inline
#endif

namespace {

/* Reason given by the system for the last failure, as " (reason)", or "" when there is none */
string system_reason() {
	if (errno == 0)
		return "";
	return string(" (") + strerror(errno) + ")";
}

/* Section type for the messages: 'v' for a printable character, its value otherwise */
string type_name(char type) {
	const unsigned char value = static_cast<unsigned char>(type);
	if (value >= 0x20 and value < 0x7F)
		return string("'") + type + "'";
	return "of value " + to_string(value);
}

/* Error in the content of the file at the given position */
[[noreturn]] KFF_COLD void throw_format_error(const Kff_file * file, uint64_t position, const string & what) {
	throw kff::FormatError(file->filename + ": byte " + to_string(position) + ": " + what);
}

[[noreturn]] KFF_COLD void throw_usage_error(const Kff_file * file, const string & what) {
	throw kff::UsageError(file->filename + ": " + what);
}

[[noreturn]] KFF_COLD void throw_io_error(const Kff_file * file, const string & what) {
	throw kff::IoError(file->filename + ": " + what + system_reason());
}

} // namespace


// Utils

template<typename T>
void store_big_endian(uint8_t * buff, size_t size, const T& data) {
	uint64_t value = data;
	for (int b = size - 1; b >= 0; --b) {
		*buff++ = value >> (8 * b);
	}
}

template<typename T>
void load_big_endian(const uint8_t * buff, size_t size, T& data) {
	data = 0;
	for (size_t b=0 ; b < size; b++) {
		data <<= 8;
		data |= buff[b];
	}
}

/* Number of bits needed by the values from 0 to max - 1: ceil(log2(max)), 0 for max = 1 */
static uint64_t bits_for_values_below(uint64_t max) {
	uint64_t bits = 0;
	while (bits < 64 and (uint64_t(1) << bits) < max)
		bits += 1;
	return bits;
}

uint64_t bytes_from_bit_array(uint64_t bits_per_elem, uint64_t nb_elem) {
	if (bits_per_elem == 0 or nb_elem == 0)
		return 0;
	else
		return ((bits_per_elem * nb_elem - 1) / 8) + 1;
}

static void rightshift8(uint8_t * bitarray, size_t length, size_t bitshift);


/* Value of the nb last nucleotides of a right aligned sequence (nb <= 32).
 * The padding bits are ignored. */
static KFF_ALWAYS_INLINE uint64_t load_nucleotides(const uint8_t * seq, uint64_t nb) {
	uint64_t value = 0;
	for (uint64_t i=0 ; i<(nb + 3) / 4 ; i++)
		value = (value << 8) | seq[i];
	return nb >= 32 ? value : value & ((uint64_t(1) << (2 * nb)) - 1);
}

/* Writes a value of nb nucleotides (nb <= 32) right aligned in (nb + 3) / 4 bytes. */
static KFF_ALWAYS_INLINE void store_nucleotides(uint8_t * seq, uint64_t nb, uint64_t value) {
	for (uint64_t i=(nb + 3) / 4 ; i>0 ; i--) {
		seq[i - 1] = (uint8_t)value;
		value >>= 8;
	}
}

/* Left shift of nb nucleotides, 0 when all the bits are shifted out. */
static KFF_ALWAYS_INLINE uint64_t shift_nucleotides(uint64_t value, uint64_t nb) {
	return nb >= 32 ? 0 : value << (2 * nb);
}


/* Copy nb nucleotides of src, starting at nucleotide src_pos, into dst at nucleotide dst_pos.
 * The nucleotide i of an array is stored in the 2 bits 7-2(i%4) and 6-2(i%4) of its byte i/4
 * (big endian order). The bits of the copied area must be 0 in dst (bitwise or).
 */
static void copy_nucleotides(uint8_t * dst, uint64_t dst_pos, const uint8_t * src, uint64_t src_pos, uint64_t nb) {
	if (nb == 0)
		return;
	src += src_pos / 4;
	dst += dst_pos / 4;
	const unsigned src_bit = 2 * (src_pos % 4);
	const unsigned dst_bit = 2 * (dst_pos % 4);
	const uint64_t bits = 2 * nb;
	const uint64_t src_bytes = (src_bit + bits + 7) / 8;
	const uint64_t dst_bytes = (dst_bit + bits + 7) / 8;
	// Mask of the bits of the last destination byte that are part of the copy
	const unsigned last_bits = (dst_bit + bits) - 8 * (dst_bytes - 1);
	const uint8_t last_mask = (uint8_t)(0xFF << (8 - last_bits));

	if (src_bit == dst_bit) {
		// Same alignment: whole bytes are copied
		if (dst_bytes == 1) {
			dst[0] |= src[0] & (0xFF >> dst_bit) & last_mask;
			return;
		}
		dst[0] |= src[0] & (0xFF >> dst_bit);
		memcpy(dst + 1, src + 1, dst_bytes - 2);
		dst[dst_bytes - 1] |= src[dst_bytes - 1] & last_mask;
		return;
	}

	// 8 bits of the source from the bit p (only the bytes of the source are read)
	auto get8 = [src, src_bytes](uint64_t p) -> uint8_t {
		const uint64_t byte = p / 8;
		const unsigned offset = p % 8;
		unsigned word = (unsigned)src[byte] << 8;
		if (offset != 0 and byte + 1 < src_bytes)
			word |= src[byte + 1];
		return (uint8_t)(word >> (8 - offset));
	};

	// First destination byte: bits dst_bit..7 receive the source bits from src_bit
	uint8_t first = dst_bit > src_bit ? (uint8_t)(get8(0) >> (dst_bit - src_bit)) : get8(src_bit - dst_bit);
	uint8_t first_mask = 0xFF >> dst_bit;
	if (dst_bytes == 1)
		first_mask &= last_mask;
	dst[0] |= first & first_mask;
	if (dst_bytes == 1)
		return;
	// Following bytes: the destination bit 8j comes from the source bit src_bit + 8j - dst_bit
	for (uint64_t j = 1; j + 1 < dst_bytes; j++)
		dst[j] = get8(src_bit + 8 * j - dst_bit);
	dst[dst_bytes - 1] |= get8(src_bit + 8 * (dst_bytes - 1) - dst_bit) & last_mask;
}


// ----- Open / Close functions -----

// Signature, version (2 bytes), encoding, uniqueness and canonicity: the header before the size of
// the metadata
static const uint64_t FIXED_HEADER_SIZE = 8;

Kff_file::Kff_file(const string & filename, const string & mode) {
	// Variable init
	this->filename = filename;
	
	this->is_writer = false;
	this->is_reader = false;
	
	this->writing_started = false;
	this->next_free = 0;
	this->buffer_size = 1 << 10; // 1 KB
	this->max_buffer_size = 1 << 20; // 1 MB
	this->file_buffer = new uint8_t[this->buffer_size];
	this->file_size = 0;
	this->delete_on_destruction = false;
	this->footer = nullptr;

	try {
		this->open(mode);
	} catch (...) {
		// The destructor is not called when the constructor throws
		delete[] this->file_buffer;
		delete this->footer;
		for (Section_Index * si : this->index)
			delete si;
		throw;
	}
}

void Kff_file::open(const string & mode) {
	this->writing_started = false;
	this->current_position = 0;
	this->read_cache_start = 0;
	this->read_cache_size = 0;

	// Determine the mode and open the file
	if (mode[0] == 'w') {
		this->is_writer = true;
		this->file_size = 0;
		this->next_free = 0;
	} else if (mode[0] == 'r') {
		this->is_reader = true;
		// If no info on the file
		if (this->file_size == 0 and this->next_free == 0) {
			// Open the fp
			errno = 0;
			this->fs.open(this->filename, fstream::binary | fstream::in);
			if (this->fs.fail())
				throw_io_error(this, "cannot open the file");
			// Compute the file length
			int64_t position = this->fs.tellp();
			this->fs.seekg(0, this->fs.end);
			this->file_size = (int64_t)(this->fs.tellp()) - position;
			// Go back to the beginning
			this->fs.seekg(0, this->fs.beg);
		}
	} else {
		throw_usage_error(this, "unknown opening mode \"" + mode + "\" (\"r\" to read, \"w\" to write)");
	}

	this->tmp_closed = false;
	this->section_open = false;
	this->header_over = false;
	this->indexed = false;
	this->footer = nullptr;
	this->footer_discovery_ended = true;

	// Write the signature and the version at the beginning of the file
	if (this->is_writer) {
		uint8_t default_encoding = 0b00011110;
		// Signature
		uint8_t buff[] = {	'K', 'F', 'F',
							KFF_FORMAT_VERSION_MAJOR, KFF_FORMAT_VERSION_MINOR,
							default_encoding,
							0 /*uniqueness*/, 0 /*canonicity*/
						};

		this->write(buff, FIXED_HEADER_SIZE);

		this->indexed = true;
		this->end_position = 0;
	}
	// Read the header
	else if (this->is_reader) {
		// Header integrity marker
		uint8_t buff[4];
		if (this->file_size + this->next_free < 3)
			throw_format_error(this, 0, "not a KFF file (shorter than its signature)");
		this->read(buff, 3);
		if (buff[0] != 'K' or buff[1] != 'F' or buff[2] != 'F')
			throw_format_error(this, 0, "not a KFF file (no KFF signature at the beginning)");

		// Version reading
		this->read(&this->major_version, 1);
		this->read(&this->minor_version, 1);
		if (KFF_FORMAT_VERSION_MAJOR < this->major_version or (KFF_FORMAT_VERSION_MAJOR == this->major_version and KFF_FORMAT_VERSION_MINOR < this->minor_version))
			throw_format_error(this, 3, "file in version " + to_string(this->major_version) + "."
				+ to_string(this->minor_version) + " of the KFF format, this library (kff-cpp-api "
				+ to_string(KFF_API_VERSION_MAJOR) + "." + to_string(KFF_API_VERSION_MINOR)
				+ ") reads the versions up to " + to_string(KFF_FORMAT_VERSION_MAJOR) + "."
				+ to_string(KFF_FORMAT_VERSION_MINOR));
		// Encoding load
		this->read_encoding();
		// Read global flags
		uint8_t flag;
		this->read(&flag, 1);
		this->uniqueness = flag != 0;

		this->read(&flag, 1);
		this->canonicity = flag != 0;
		// Read metadata size
		this->read(buff, 4);
		load_big_endian(buff, 4, this->metadata_size);


		// Footer integrity marker
		uint64_t saved_position = this->tellp();
		this->jump_to(3, true);
		this->end_position = this->tellp();
		this->read(buff, 3);
		this->jump_to(saved_position);
		if (buff[0] != 'K' or buff[1] != 'F' or buff[2] != 'F')
			throw_format_error(this, this->end_position, "truncated or corrupted file (no KFF signature at the end)");

		// Back to the start
		this->footer_discovery_ended = false;
		// Discover footer
		this->footer_discovery();
		this->index_discovery();
	}
}

void Kff_file::close(bool write_buffer) {
	if (this->is_writer and this->section_open) {
		// The file stays open: the caller can close the section, then the file
		if (write_buffer)
			throw_usage_error(this, "a section is still open: close it before closing the file");
		// The section is discarded with the file
		this->section_open = false;
	}

	if (this->is_writer) {
		// A discarded file is deleted at the destruction even if its last writings fail
		if (not write_buffer)
			this->delete_on_destruction = true;
		try {
			// File closed just after its fixed header (signature, version, encoding, flags):
			// the header is completed with empty metadata. The bytes that the caller wrote
			// directly with write() are left as they are.
			if (not this->header_over and this->current_position == FIXED_HEADER_SIZE)
				this->complete_header();
			// Write the index
			if (this->indexed)
				this->write_footer();
			// Write the signature
			char signature[] = {'K', 'F', 'F'};
			this->write((uint8_t *)signature, 3);

			// Write the end of the file
			if (write_buffer) {
				// The file was never opened
				if (not this->writing_started) {
					this->create_file();
				} else if (this->tmp_closed) {
					this->reopen();
				}
				// Write the buffer
				errno = 0;
				this->fs.write((char *)this->file_buffer, this->next_free);
				if (this->fs.fail())
					throw_io_error(this, "cannot write the file");
				this->file_size += this->next_free;
				this->next_free = 0;
			}

			if (this->fs.is_open()) {
				errno = 0;
				this->fs.close();
				if (this->fs.fail() and write_buffer)
					throw_io_error(this, "cannot close the file");
			}
		} catch (...) {
			// The file cannot be finished: the object is closed anyway, a new call to close()
			// must not write the footer a second time.
			if (this->fs.is_open())
				this->fs.close();
			this->tmp_closed = false;
			this->is_writer = false;
			throw;
		}
	}
	else if (this->is_reader) {
		// Close the file: Windows cannot delete an open file (discarded file deleted at the
		// destruction), and the object can stay alive a long time (e.g. in merge). A new
		// opening for reading opens it again.
		if (this->fs.is_open())
			this->fs.close();
		this->fs.clear();
		// Release the read cache
		std::vector<uint8_t>().swap(this->read_cache);
		this->read_cache_start = 0;
		this->read_cache_size = 0;
	}

	this->tmp_closed = false;
	this->is_writer = false;
	this->is_reader = false;
}


Kff_file::~Kff_file() {
	// A destructor cannot throw: the error of the closing is reported on stderr, as the last
	// way to report it, unless an exception in flight already reports an error. Calling close()
	// before the destruction gives the error as an exception.
	const bool unwinding = std::uncaught_exceptions() > 0;
	try {
		if (this->is_writer and this->section_open) {
			// A section was not closed (forgotten, or an exception left it): the file is not
			// finished, it is discarded
			this->close(false);
			if (not unwinding)
				cerr << "kff-cpp-api: " << this->filename << ": a section was not closed, the unfinished file is deleted" << endl;
		} else {
			this->close();
		}
	} catch (const std::exception & e) {
		if (not unwinding)
			cerr << "kff-cpp-api: error when the destructor closes the file: " << e.what() << endl;
	}

	delete[] this->file_buffer;
	// Discarded file: deleted if it was created on the disk (writing_started is reset when the
	// file is opened again for reading, file_size then counts the bytes saved on the disk)
	if (this->delete_on_destruction and (this->writing_started or this->file_size > 0)) {
		remove(this->filename.c_str());
	}

	if (this->footer != nullptr)
		delete this->footer;

	for (Section_Index * si : this->index)
		delete si;
}


void Kff_file::set_indexation(bool indexed) {
	if (this->is_writer)
		this->indexed = indexed;
}


void Kff_file::register_position(char section_type) {
	if (this->is_writer and this->indexed) {
		const int64_t position = this->tellp();
		// The sections are usually registered in the order of the file: the position is then
		// inserted at the end of the map without search (same result as operator[])
		if (this->section_positions.empty() or this->section_positions.rbegin()->first < position)
			this->section_positions.emplace_hint(this->section_positions.end(), position, section_type);
		else
			this->section_positions[position] = section_type;
	}
}


void Kff_file::complete_header() {
	if (this->header_over)
		return;

	// If the metadata has not been read, jump over
	if (this->is_reader) {
		this->jump(this->metadata_size);
	}

	// If metadata has not been write, write a 0 byte one.
	else if (this->is_writer) {
		this->write_metadata(0, nullptr);
	}

	this->header_over = true;
}


void Kff_file::footer_discovery() {
	int64_t current_pos = this->tellp();

	// Look at the footer: the file ends with "footer_size\0" + 8 bytes + "KFF".
	// The footer is optional, small files cannot contain one.
	bool footer_present = false;
	if (this->file_size + this->next_free >= 23) {
		this->jump_to(23, true);
		char name[11];
		this->read((uint8_t *)name, 11);
		footer_present = memcmp(name, "footer_size", 11) == 0;
	}

	if (footer_present) {
		this->jump(1); // remove the '\0'

		uint64_t size = 0;
		uint8_t buff[8];
		this->read(buff, 8);
		load_big_endian(buff, 8, size);
		if (size > this->file_size + this->next_free - 3)
			throw_format_error(this, this->tellp() - 8, "footer_size = " + to_string(size) + " is larger than the file");
		// Jump to value section start
		this->jump_to(size+3, true);

		this->footer = new Section_GV(this);
		this->footer->close();
	}

	this->footer_discovery_ended = true;
	this->jump_to(current_pos);
}


void Kff_file::index_discovery() {
	int64_t current_pos = this->tellp();
	bool header_over = this->header_over;
	this->complete_header();

	// Search in footer
	if (this->footer != nullptr and this->footer->vars.find("first_index") != this->footer->vars.end()) {
		this->indexed = true;
		this->read_index((int64_t)this->footer->vars["first_index"]);
	}

	// Search first section
	if (not this->indexed) {
		char type = (char)this->peek_byte();
		if (type == 'i') {
			this->indexed = true;
			this->read_index(this->tellp());
		}

	}

	this->header_over = header_over;

	this->jump_to(current_pos);
}


void Kff_file::read_index(int64_t position) {
	int64_t init_pos = this->tellp();
	// Positions of the index sections already read: an index section cannot be chained twice
	std::set<int64_t> read_positions;

	while (position != 0) {
		if (not read_positions.insert(position).second)
			throw_format_error(this, position, "the chain of the index sections loops back to this section");
		// Move to the beginning
		this->jump_to(position);
		// read the local index content
		Section_Index * si = new Section_Index(this);
		this->index.push_back(si);
		si->close();
		// Update index position to the next index section
		if (si->next_index == 0)
			position = 0;
		else {
			position = this->tellp() + si->next_index;
		}
	}

	this->jump_to(init_pos);
}


// Size of the read cache. Moderate because a reader is created for each input file of a merge.
static const uint64_t READ_CACHE_CAPACITY = 1 << 16; // 64 KB

void Kff_file::read(uint8_t * bytes, uint64_t size) {
	if (not this->is_reader)
		throw_usage_error(this, this->is_writer ? "cannot read a file opened for writing" : "cannot read a closed file");

	// Fast path: all the bytes are in the read cache
	if (this->current_position >= this->read_cache_start and
		this->current_position + size <= this->read_cache_start + this->read_cache_size) {
		if (size > 0)
			memcpy(bytes, this->read_cache.data() + (this->current_position - this->read_cache_start), size);
		this->current_position += size;
		return;
	}

	this->read_uncached(bytes, size);
}

void Kff_file::read_uncached(uint8_t * bytes, uint64_t size) {
	// Part of the bytes stored in the file on disk
	while (size > 0 and this->current_position < this->file_size) {
		const uint64_t cache_end = this->read_cache_start + this->read_cache_size;
		if (this->current_position >= this->read_cache_start and this->current_position < cache_end) {
			// Copy what is available in the cache
			uint64_t nb = std::min(size, cache_end - this->current_position);
			memcpy(bytes, this->read_cache.data() + (this->current_position - this->read_cache_start), nb);
			bytes += nb;
			size -= nb;
			this->current_position += nb;
		} else if (size >= READ_CACHE_CAPACITY) {
			// Large reads bypass the cache
			uint64_t nb = std::min(size, this->file_size - this->current_position);
			this->disk_read(bytes, nb, this->current_position);
			bytes += nb;
			size -= nb;
			this->current_position += nb;
		} else {
			this->fill_read_cache(this->current_position);
		}
	}

	// Part of the bytes in the memory buffer (file not entirely written on disk)
	if (this->current_position >= this->file_size) {
		uint64_t buffer_position = this->current_position - this->file_size;
		if (buffer_position + size > this->next_free)
			throw_format_error(this, this->current_position, "unexpected end of the file (file of "
				+ to_string(this->file_size + this->next_free) + " bytes)");

		if (size > 0)
			memcpy(bytes, this->file_buffer + buffer_position, size);
		this->current_position += size;
	}
}

void Kff_file::disk_read(uint8_t * bytes, uint64_t size, uint64_t position) {
	errno = 0;
	// File not opened
	if (not this->fs.is_open()) {
		this->fs.open(this->filename, fstream::binary | fstream::in);
		if (this->fs.fail())
			throw_io_error(this, "cannot open the file");
	}

	this->fs.seekg(position);
	this->fs.read((char *)bytes, size);
	if (this->fs.fail()) {
		this->fs.clear();
		throw_io_error(this, "cannot read " + to_string(size) + " bytes at byte " + to_string(position));
	}
}

void Kff_file::fill_read_cache(uint64_t position) {
	if (this->read_cache.size() < READ_CACHE_CAPACITY)
		this->read_cache.resize(READ_CACHE_CAPACITY);

	uint64_t nb = std::min(READ_CACHE_CAPACITY, this->file_size - position);
	// Invalidate the cache before reading (disk_read can stop the program)
	this->read_cache_size = 0;
	this->disk_read(this->read_cache.data(), nb, position);
	this->read_cache_start = position;
	this->read_cache_size = nb;
}

uint8_t Kff_file::peek_byte() {
	// Byte on disk
	if (this->current_position < this->file_size) {
		if (this->current_position < this->read_cache_start or
			this->current_position >= this->read_cache_start + this->read_cache_size)
			this->fill_read_cache(this->current_position);
		return this->read_cache[this->current_position - this->read_cache_start];
	}
	// Byte in the memory buffer
	if (this->current_position < this->file_size + this->next_free)
		return this->file_buffer[this->current_position - this->file_size];
	// End of the file
	return 0;
}

/* Error of a writing function called on a file that is not open for writing */
[[noreturn]] KFF_COLD static void throw_not_writable(const Kff_file * file) {
	throw_usage_error(file, file->is_reader ? "cannot write in a file opened for reading" : "cannot write in a closed file");
}

void Kff_file::create_file() {
	errno = 0;
	this->fs.open(this->filename, fstream::binary | fstream::out);
	if (this->fs.fail())
		throw_io_error(this, "cannot create the file");
	this->writing_started = true;
}

void Kff_file::write(const uint8_t * bytes, uint64_t size) {
	if (not this->is_writer)
		throw_not_writable(this);

	uint64_t buff_space = this->buffer_size - this->next_free;

	// Resize buffer
	while (buff_space < size and this->buffer_size < this->max_buffer_size) {
		// Enlarge the buffer
		this->buffer_size *= 2;
		uint8_t * next_buffer = new uint8_t[this->buffer_size];
		// Copy the previous values
		memcpy(next_buffer, this->file_buffer, this->next_free);
		buff_space = this->buffer_size - this->next_free;
		// Fill the empty part with 0s
		memset(next_buffer + this->next_free, 0, buff_space);
		// remove the previous space
		delete[] this->file_buffer;
		this->file_buffer = next_buffer;
	}

	// fill the buffer
	if (buff_space >= size) {
		if (size > 0)
			memcpy(this->file_buffer + this->next_free, bytes, size);
		this->next_free += size;
	}
	// Not enought space, write the file
	else {
		// Open the file if needed
		if (not this->writing_started) {
			this->create_file();
		} else if (this->tmp_closed) {
			this->reopen();
		}

		errno = 0;
		this->fs.write((char*)this->file_buffer, this->next_free);
		this->fs.write((char*)bytes, size);
		if (this->fs.fail())
			throw_io_error(this, "cannot write the file");
		this->file_size += this->next_free + size;
		this->next_free = 0;
	}

	this->current_position += size;
}

void Kff_file::write_at(const uint8_t * bytes, uint64_t size, uint64_t position) {
	if (not this->is_writer)
		throw_not_writable(this);

	if (position > this->file_size + this->next_free)
		throw_usage_error(this, "cannot write at byte " + to_string(position) + ", after the end of the file ("
			+ to_string(this->file_size + this->next_free) + " bytes)");

	// Write the file on disk
	if (position < this->file_size) {
		// Only in file
		if (position + size <= this->file_size) {
			if (this->tmp_closed) {
				this->reopen();
			}
			errno = 0;
			this->fs.seekp(position);
			this->fs.write((char*)bytes, size);
			if (this->fs.fail())
				throw_io_error(this, "cannot write at byte " + to_string(position));
			this->fs.seekp(this->file_size);
		}
		// On both file and buffer
		else {
			uint64_t in_file_size = this->file_size - position;
			// Write the file part
			this->write_at(bytes, in_file_size, position);
			// Write the buffer part
			this->write_at(bytes + in_file_size, size - in_file_size, position + in_file_size);
		}
	}
	// Write the buffer in RAM
	else {
		uint64_t corrected_position = position - this->file_size;
		
		// Write in the current buffer space
		if (corrected_position + size <= this->next_free) {
			memcpy(this->file_buffer + corrected_position, bytes, size);
		}
		// Spillover the buffer
		else {
			this->next_free = corrected_position;
			this->write(bytes, size);
		}
	}
}

/* Place for size bytes at the end of the write buffer of the file, nullptr when they do not fit in
 * the current buffer (Kff_file::write() then enlarges the buffer or saves it on disk). The bytes
 * written there are added to the file by commit_write(), as Kff_file::write() does. A block of a
 * section is then written with one test instead of one call to write() per field. */
static KFF_ALWAYS_INLINE uint8_t * buffer_space(Kff_file * file, uint64_t size) {
	if (file->is_writer and size <= file->buffer_size - file->next_free)
		return file->file_buffer + file->next_free;
	return nullptr;
}

static KFF_ALWAYS_INLINE void commit_write(Kff_file * file, uint64_t size) {
	file->next_free += size;
	file->current_position += size;
}

/* memcpy of n bytes without a call to the library for the small sizes of the fields of a block */
static KFF_ALWAYS_INLINE void copy_bytes(uint8_t * dst, const uint8_t * src, uint64_t n) {
	if (n > 16) {
		memcpy(dst, src, n);
	} else if (n >= 8) {
		uint64_t first, last;
		memcpy(&first, src, 8);
		memcpy(&last, src + n - 8, 8);
		memcpy(dst, &first, 8);
		memcpy(dst + n - 8, &last, 8);
	} else if (n >= 4) {
		uint32_t first, last;
		memcpy(&first, src, 4);
		memcpy(&last, src + n - 4, 4);
		memcpy(dst, &first, 4);
		memcpy(dst + n - 4, &last, 4);
	} else {
		for (uint64_t i=0 ; i<n ; i++)
			dst[i] = src[i];
	}
}


/* Address of the size bytes at the current position of a file in reading mode when they are all in
 * its read cache, nullptr otherwise (Kff_file::read() then reads them). The bytes used are
 * consumed by commit_read(), as Kff_file::read() does. A block of a section is then read with one
 * test instead of one call to read() per field. */
static KFF_ALWAYS_INLINE const uint8_t * cached_bytes(const Kff_file * file, uint64_t size) {
	if (file->is_reader and file->current_position >= file->read_cache_start and
		file->current_position + size <= file->read_cache_start + file->read_cache_size)
		return file->read_cache.data() + (file->current_position - file->read_cache_start);
	return nullptr;
}

static KFF_ALWAYS_INLINE void commit_read(Kff_file * file, uint64_t size) {
	file->current_position += size;
}


uint64_t Kff_file::tellp() const {
	return this->current_position;
}


/* Error of a jump out of the file. In reading mode, the positions come from the content of the file:
 * the file is invalid. In writing mode, the caller asked for the position. */
[[noreturn]] KFF_COLD static void throw_out_of_file(const Kff_file * file, const string & where) {
	const string what = "jump " + where + " the file (" + to_string(file->file_size + file->next_free) + " bytes)";
	if (file->is_reader)
		throw_format_error(file, file->current_position, what);
	throw_usage_error(file, what);
}

void Kff_file::jump(int64_t size) {
	if (size < 0 and static_cast<uint64_t>(-(size + 1)) >= this->current_position)
		throw_out_of_file(this, "before the beginning of");
	this->jump_to(this->current_position + size);
}

void Kff_file::jump_to(uint64_t position, bool from_end) {
	if (this->file_size + this->next_free < position)
		throw_out_of_file(this, from_end ? "before the beginning of" : "after the end of");

	// Determine absolute position
	if (from_end) {
		position = this->file_size + this->next_free - position;
	}

	// In reading mode, the read cache is used: the stream is moved only when the cache is refilled
	if (this->is_reader) {
		this->current_position = position;
		return;
	}

	// Jump into the written file
	if (position < this->file_size) {
		this->fs.seekp(position);
	}
	// Jump into the buffer
	else {
		this->fs.seekg(0, this->fs.end);
	}
	this->current_position = position;
}


void Kff_file::tmp_close() {
	if (this->is_writer and this->fs.is_open()) {
		this->fs.close();
		this->fs.clear();
		this->tmp_closed = true;
	}
}


void Kff_file::reopen() {
	if (this->tmp_closed) {
		auto streammode = fstream::binary | fstream::out | fstream::in | fstream::ate;

		// Open the file
		errno = 0;
		this->fs.open(this->filename, streammode);
		if (this->fs.fail())
			throw_io_error(this, "cannot open the file again");
		this->tmp_closed = false;
	}
}


void Kff_file::write_footer() {
	Section_Index si(this);

	// Compute end position
	int64_t position = si.beginning + 17 + 9 * this->section_positions.size();
	// Add the values
	for (auto & it : this->section_positions) {
		si.register_section(it.second, it.first - position);
	}

	si.close();

	// Write a value section to register everything
	Section_GV sgv(this);
	sgv.write_var("first_index", si.beginning);
	sgv.write_var("footer_size", 9 + 2 * (12 + 8));
	sgv.close();
}


// ----- Header functions -----

void Kff_file::write_encoding(uint8_t a, uint8_t c, uint8_t g, uint8_t t) {
	// Value masking
	a &= 0b11; c &= 0b11; g &= 0b11; t &= 0b11;

	// Verification of the differences (explicit check: must not depend on NDEBUG).
	if (a == c or a == g or a == t or c == g or c == t or g == t)
		throw_usage_error(this, "invalid encoding: the 2-bit values of A, C, G and T must be different");

	// set values
	this->encoding[0] = a;
	this->encoding[1] = c;
	this->encoding[2] = g;
	this->encoding[3] = t;

	// Write to file
	uint8_t code = (a << 6) | (c << 4) | (g << 2) | t;
	this->write_at(&code, 1, 5);
}

void Kff_file::set_uniqueness(bool uniqueness) {
	uint8_t bit_uniq = uniqueness ? 1 : 0;
	this->write_at(&bit_uniq, 1, 6);
}
void Kff_file::set_canonicity(bool canonicity) {
	uint8_t bit_canon = canonicity ? 1 : 0;
	this->write_at(&bit_canon, 1, 7);
}

void Kff_file::write_encoding(const uint8_t * encoding) {
	this->write_encoding(encoding[0], encoding[1], encoding[2], encoding[3]);
}

void Kff_file::read_encoding() {
	uint8_t code, a, c, g, t;
	// Get code values
	this->read(&code, 1);

	// Split each nucleotide encoding
	this->encoding[0] = a = (code >> 6) & 0b11;
	this->encoding[1] = c = (code >> 4) & 0b11;
	this->encoding[2] = g = (code >> 2) & 0b11;
	this->encoding[3] = t = code & 0b11;

	// Verification of the encoding
	if (a == c or a == g or a == t or c == g or c == t or g == t)
		throw_format_error(this, 5, "invalid encoding: two nucleotides have the same 2-bit value");
}

void Kff_file::write_metadata(uint32_t size, const uint8_t * data) {
	if (not this->is_writer)
		throw_not_writable(this);
	if (this->header_over)
		throw_usage_error(this, "the metadata must be written before the first section, and only once");

	uint8_t buff[4];
	store_big_endian(buff, 4, size);
	this->write(buff, 4);
	this->write(data, size);

	this->header_over = true;
}


void Kff_file::read_metadata(uint8_t * data) {
	this->read(data, this->metadata_size);
	this->header_over = true;
}

bool Kff_file::jump_next_section() {
	if (not is_reader)
		return false;
	char section_type = read_section_type();
	if (this->current_position == this->file_size + this->next_free)
		return false;
	if (section_type == 'r' or section_type == 'm') {
		std::unique_ptr<Block_section_reader> section(Block_section_reader::construct_section(this));
		section->jump_section();
		return true;
	}
	return false;
}


// ----- Sections -----

char Kff_file::read_section_type() {
	// Verify that header has been read.
	if (not this->header_over) {
		this->complete_header();
	}

	return (char)this->peek_byte();
}


Section::Section(Kff_file * file) {
	this->file = file;
	if (file->is_writer and file->section_open)
		throw_usage_error(file, "a section is already open: close it before opening another one");

	if (not file->header_over and file->footer_discovery_ended) {
		file->complete_header();
	}

	this->beginning = file->tellp();
}

void Section::close() {
	if (this->file != nullptr and this->file->is_writer)
		this->file->section_open = false;
	this->file = nullptr;
}


/* Error of a section used after its close() */
[[noreturn]] KFF_COLD static void throw_closed_section() {
	throw kff::UsageError("kff-cpp-api: use of a section after its close()");
}

static KFF_ALWAYS_INLINE void check_not_closed(const Section * section) {
	if (section->file == nullptr)
		throw_closed_section();
}


Section * SectionBuilder::build(Kff_file * file) {
	char type = file->read_section_type();
	switch (type) {
		case 'i':
			return new Section_Index(file);
		case 'v':
			return new Section_GV(file);
		case 'r':
			return new Section_Raw(file);
		case 'm':
			return new Section_Minimizer(file);
		default:
			throw_format_error(file, file->tellp(), "unknown section type " + type_name(type));
	}
}


// ----- Global variables sections -----

Section_GV::Section_GV(Kff_file * file) : Section(file) {
	this->nb_vars = 0;
	this->file->global_vars.clear();

	if (this->file->is_reader) {
		this->read_section();
	}

	if (file->is_writer) {
		if (file->indexed)
			file->register_position('v');
		char type = 'v';
		this->file->write((uint8_t *)&type, 1);
		file->section_open = true;
	}
}

void Section_GV::write_var(const string & var_name, uint64_t value) {
	check_not_closed(this);
	// The name is written as a C string: a null character would end it
	if (var_name.find('\0') != string::npos)
		throw_usage_error(this->file, "invalid name of variable (null character): \"" + var_name.substr(0, var_name.find('\0')) + "...\"");
	this->vars[var_name] = value;
	// A variable written twice is stored once
	this->nb_vars = this->vars.size();
	this->file->global_vars[var_name] = value;
}

void Section_GV::read_section() {
	char type = '\0';
	this->file->read((uint8_t *)&type, 1);
	if (type != 'v')
		throw_format_error(this->file, this->beginning, "expected a 'v' section, found a section " + type_name(type));

	uint8_t buff[8];
	this->file->read(buff, 8);
	load_big_endian(buff, 8, this->nb_vars);
	for (uint64_t i=0 ; i<nb_vars ; i++) {
		this->read_var();
	}
}

void Section_GV::read_var() {
	if (file->tellp() >= file->end_position)
		throw_format_error(this->file, this->beginning, "end of the file inside the 'v' section");

	// Name reading
	stringstream ss;
	char c = 'o';
	this->file->read((uint8_t *)&c, 1);
	while (c != '\0') {
		ss << c;
		this->file->read((uint8_t *)&c, 1);
	}

	// Value reading
	uint64_t value = 0;
	uint8_t buff[8];
	this->file->read(buff, 8);
	load_big_endian(buff, 8, value);

	// Saving
	string name = ss.str();
	this->vars[name] = value;
	this->file->global_vars[name] = value;
}

void Section_GV::copy(Kff_file * file) {
	// Remove empty variable sections
	if (this->vars.size() == 0)
		return;

	// Open the copy
	Section_GV sgv(file);
	// Copy all the variables
	for (const auto & it : this->vars) {
		sgv.write_var(it.first, it.second);
	}
	// Clos the copy
	sgv.close();
}

void Section_GV::close() {
	if (this->file == nullptr)
		return;
	if (file->is_writer) {
		uint8_t buff[8];
		// write the number of block values
		store_big_endian(buff, 8, this->nb_vars);
		this->file->write(buff, 8);
		// Write the variables
		for (std::map<std::string,uint64_t>::iterator var_tuple=this->vars.begin() ; var_tuple != this->vars.end() ; var_tuple++) {
			const string & name = var_tuple->first;
			this->file->write((const uint8_t *)name.c_str(), name.length()+1);
			store_big_endian(buff, 8, var_tuple->second);
			this->file->write(buff, 8);
		}
	}

	Section::close();
}



Section_Index::Section_Index(Kff_file * file) : Section(file) {
	char type;
	uint8_t buff[8];

	this->next_index = 0;
	if (file->is_writer)
		file->section_open = true;

	if (this->file->is_reader) {
		this->file->read((uint8_t *)&type, 1);
		if (type != 'i')
			throw_format_error(this->file, this->beginning, "expected an 'i' section, found a section " + type_name(type));

		uint64_t nb_vars;
		this->file->read(buff, 8);
		load_big_endian(buff, 8, nb_vars);

		// Entries (1 byte type + 8 bytes position) are read by chunks. They are usually
		// sorted by position: the end of the map is a good insertion hint.
		const uint64_t entry_size = 9;
		const uint64_t chunk_entries = 4096;
		std::vector<uint8_t> entries(std::min(nb_vars, chunk_entries) * entry_size);
		for (uint64_t first=0 ; first<nb_vars ; first+=chunk_entries) {
			const uint64_t nb_entries = std::min(chunk_entries, nb_vars - first);
			this->file->read(entries.data(), nb_entries * entry_size);
			for (uint64_t i=0 ; i<nb_entries ; i++) {
				uint8_t * entry = entries.data() + i * entry_size;
				int64_t idx = 0;
				load_big_endian(entry + 1, 8, idx);
				// Same behaviour as index[idx] = type (the last value wins)
				this->index.emplace_hint(this->index.end(), idx, (char)entry[0])->second = (char)entry[0];
			}
		}

		if (nb_vars != this->index.size())
			throw_format_error(this->file, this->beginning, "the 'i' section lists the same position twice");

		this->file->read(buff, 8);
		load_big_endian(buff, 8, this->next_index);
	}
}

void Section_Index::register_section(char section_type, int64_t pos) {
	// Usually registered in the order of the positions: inserted at the end of the map without
	// search (same result as operator[])
	if (this->index.empty() or this->index.rbegin()->first < pos)
		this->index.emplace_hint(this->index.end(), pos, section_type);
	else
		this->index[pos] = section_type;
}

void Section_Index::set_next_index(int64_t index) {
	this->next_index = index;
}

void Section_Index::close() {
	if (this->file == nullptr)
		return;
	if (this->file->is_writer) {
		uint8_t buff[8];
		// Section header
		char type = 'i';
		this->file->write((uint8_t *)&type, 1);
		store_big_endian(buff, 8, this->index.size());
		this->file->write(buff, 8);
		// Write index
		for (std::map<int64_t, char>::iterator it=this->index.begin(); it!=this->index.end(); ++it) {
			// Section type
			type = it->second;
			this->file->write((uint8_t *)&type, 1);
			// Section index
			store_big_endian(buff, 8, it->first);
			this->file->write(buff, 8);
		}
		store_big_endian(buff, 8, this->next_index);
		this->file->write(buff, 8);
	}

	Section::close();
}



Block_section_reader * Block_section_reader::construct_section(Kff_file * file) {
	// Very and complete if needed the header
	file->complete_header();

	char type = file->read_section_type();
	if (type == 'r') {
		return new Section_Raw(file);
	} else if (type == 'm') {
		return new Section_Minimizer(file);
	} else
		return nullptr;
}


/* Value of the variable name, needed by the section of type section_type that starts at the current
 * position of the file. A missing variable is an invalid file in reading mode, and a variable
 * that the caller forgot to declare in writing mode. */
static uint64_t section_variable(const Kff_file * file, char section_type, const char * name) {
	const auto it = file->global_vars.find(name);
	if (it == file->global_vars.end()) {
		const string section = string("'") + section_type + "' section";
		if (file->is_reader)
			throw_format_error(file, file->current_position, section + " without the variable " + name);
		throw_usage_error(file, string("declare the variable ") + name + " in a 'v' section before opening a " + section);
	}
	return it->second;
}


/* Checks the variables of a section of blocks of type 'r' or 'm' (m is only used for 'm'). The
 * bounds avoid the overflows of the computed sizes. */
static void check_section_variables(const Kff_file * file, char type, uint64_t k, uint64_t m, uint64_t max, uint64_t data_size) {
	const uint64_t limit = uint64_t(1) << 60;
	string problem;
	if (k == 0)
		problem = "k = 0";
	else if (max == 0)
		problem = "max = 0";
	else if (k > limit or max > limit)
		problem = "k or max is larger than 2^60";
	else if (data_size != 0 and max > limit / data_size)
		problem = "max * data_size is larger than 2^60";
	else if (type == 'm' and m > k)
		problem = "m = " + to_string(m) + " is larger than k = " + to_string(k);
	if (problem.empty())
		return;

	const string what = string("invalid variables for a '") + type + "' section: " + problem;
	if (file->is_reader)
		throw_format_error(file, file->current_position, what);
	throw_usage_error(file, what);
}


/* Number of kmers of a block read in the file: from 1 to max */
[[noreturn]] KFF_COLD static void throw_bad_nb_kmers(const Kff_file * file, uint64_t nb_kmers, uint64_t max) {
	throw_format_error(file, file->current_position, "block of " + to_string(nb_kmers)
		+ " kmers, the section allows from 1 to max = " + to_string(max) + " kmers per block");
}

static KFF_ALWAYS_INLINE void check_nb_kmers(const Kff_file * file, uint64_t nb_kmers, uint64_t max) {
	if (nb_kmers == 0 or nb_kmers > max)
		throw_bad_nb_kmers(file, nb_kmers, max);
}

/* Position of the minimizer read in the file: the m nucleotides of the minimizer are in the
 * seq_size nucleotides of the sequence (seq_size >= m: k >= m and at least one kmer). */
[[noreturn]] KFF_COLD static void throw_bad_mini_pos(const Kff_file * file, uint64_t mini_pos, uint64_t seq_size, uint64_t m) {
	throw_format_error(file, file->current_position, "minimizer at position " + to_string(mini_pos)
		+ " in a sequence of " + to_string(seq_size) + " nucleotides (m = " + to_string(m) + ")");
}

static KFF_ALWAYS_INLINE void check_mini_pos(const Kff_file * file, uint64_t mini_pos, uint64_t seq_size, uint64_t m) {
	if (mini_pos > seq_size - m)
		throw_bad_mini_pos(file, mini_pos, seq_size, m);
}


/* Block of seq_size nucleotides given by the caller: seq_size - k + 1 kmers, from 1 to max, and a
 * number that fits in the field of field_bytes bytes (when max is a power of 256, max kmers do not
 * fit: the field has ceil(log2(max)) bits) */
[[noreturn]] KFF_COLD static void throw_bad_block_size(const Kff_file * file, uint64_t seq_size, uint64_t k, uint64_t max) {
	if (seq_size < k)
		throw_usage_error(file, "sequence of " + to_string(seq_size) + " nucleotides, shorter than k = " + to_string(k));
	const uint64_t nb_kmers = seq_size - k + 1;
	if (nb_kmers > max)
		throw_usage_error(file, "block of " + to_string(nb_kmers) + " kmers, more than max = " + to_string(max));
	throw_usage_error(file, "block of " + to_string(nb_kmers) + " kmers: when max = " + to_string(max)
		+ " is a power of 256, the field of the number of kmers holds at most max - 1");
}

static KFF_ALWAYS_INLINE void check_block_size(const Kff_file * file, uint64_t seq_size, uint64_t k, uint64_t max, uint8_t field_bytes) {
	if (seq_size < k or seq_size - k >= max
			or (field_bytes != 0 and field_bytes < 8 and ((seq_size - k + 1) >> (8 * field_bytes)) != 0))
		throw_bad_block_size(file, seq_size, k, max);
}

/* Position of the minimizer given by the caller: its m nucleotides are in the seq_size
 * nucleotides of the sequence */
[[noreturn]] KFF_COLD static void throw_bad_mini_pos_to_write(const Kff_file * file, uint64_t mini_pos, uint64_t seq_size, uint64_t m) {
	throw_usage_error(file, "minimizer at position " + to_string(mini_pos) + " in a sequence of "
		+ to_string(seq_size) + " nucleotides (m = " + to_string(m) + ")");
}

static KFF_ALWAYS_INLINE void check_mini_pos_to_write(const Kff_file * file, uint64_t mini_pos, uint64_t seq_size, uint64_t m) {
	if (mini_pos > seq_size - m)
		throw_bad_mini_pos_to_write(file, mini_pos, seq_size, m);
}


// ----- Raw sequence section -----

Section_Raw::Section_Raw(Kff_file * file) : Section(file){
	uint64_t k = section_variable(file, 'r', "k");
	uint64_t max = section_variable(file, 'r', "max");
	uint64_t data_size = section_variable(file, 'r', "data_size");
	check_section_variables(file, 'r', k, 0, max, data_size);

	this->nb_blocks = 0;

	this->k = k;
	this->max = max;
	this->data_size = data_size;

	// Computes the number of bytes needed to store the number of kmers in each block
	uint64_t nb_bits = bits_for_values_below(max);
	this->nb_kmers_bytes = static_cast<uint8_t>(bytes_from_bit_array(nb_bits, 1));

	if (file->is_reader) {
		this->read_section_header();
	}

	if (file->is_writer) {
		if (file->indexed)
			file->register_position('r');
		// Type and number of blocks (written by close())
		uint8_t header[1 + 8] = {'r'};
		this->file->write(header, sizeof(header));
		file->section_open = true;
	}
}

uint32_t Section_Raw::read_section_header() {
	char type;
	this->file->read((uint8_t *)&type, 1);
	if (type != 'r')
		throw_format_error(this->file, this->beginning, "expected an 'r' section, found a section " + type_name(type));

	uint8_t buff[8];
	this->file->read(buff, 8);
	load_big_endian(buff, 8, this->nb_blocks);
	this->remaining_blocks = this->nb_blocks;

	return this->nb_blocks;
}

void Section_Raw::write_compacted_sequence(const uint8_t * seq, uint64_t seq_size, const uint8_t * data_array) {
	check_not_closed(this);
	check_block_size(this->file, seq_size, this->k, this->max, this->nb_kmers_bytes);
	uint64_t nb_kmers = seq_size - k + 1;
	uint64_t seq_bytes_needed = (seq_size + 3) / 4;
	uint64_t data_bytes_needed = data_size * nb_kmers;

	// Usual case: the block is written at once in the buffer of the file
	const uint64_t block_size = this->nb_kmers_bytes + seq_bytes_needed + data_bytes_needed;
	uint8_t * block = buffer_space(this->file, block_size);
	if (block != nullptr) {
		store_big_endian(block, this->nb_kmers_bytes, nb_kmers);
		block += this->nb_kmers_bytes;
		if (seq_bytes_needed > 0)
			copy_bytes(block, seq, seq_bytes_needed);
		if (data_bytes_needed > 0)
			copy_bytes(block + seq_bytes_needed, data_array, data_bytes_needed);
		commit_write(this->file, block_size);
		this->nb_blocks += 1;
		return;
	}

	uint8_t buff[8];
	// 1 - Write nb kmers
	store_big_endian(buff, this->nb_kmers_bytes, nb_kmers);
	this->file->write(buff, this->nb_kmers_bytes);
	// 2 - Write sequence
	this->file->write(seq, seq_bytes_needed);
	// 3 - Write data
	this->file->write(data_array, data_bytes_needed);

	this->nb_blocks += 1;
}

uint64_t Section_Raw::read_compacted_sequence(uint8_t* seq, uint8_t* data) {
	check_not_closed(this);
	// Usual case: the whole block is in the read cache of the file
	const uint8_t * block = cached_bytes(this->file, this->nb_kmers_bytes);
	if (block != nullptr) {
		uint64_t nb_kmers_in_block = 1;
		if (nb_kmers_bytes != 0) {
			load_big_endian(block, this->nb_kmers_bytes, nb_kmers_in_block);
			check_nb_kmers(this->file, nb_kmers_in_block, this->max);
		}
		const size_t seq_bytes_needed = (nb_kmers_in_block + k - 1 + 3) / 4;
		const uint64_t data_bytes_used = data_size * nb_kmers_in_block;
		const uint64_t block_size = this->nb_kmers_bytes + seq_bytes_needed + data_bytes_used;
		if (cached_bytes(this->file, block_size) != nullptr) {
			block += this->nb_kmers_bytes;
			copy_bytes(seq, block, seq_bytes_needed);
			copy_bytes(data, block + seq_bytes_needed, data_bytes_used);
			commit_read(this->file, block_size);
			this->remaining_blocks -= 1;
			return nb_kmers_in_block;
		}
	}

	uint8_t buff[8];
	uint64_t nb_kmers_in_block = 1;
	// 1 - Read the number of kmers in the sequence
	if (nb_kmers_bytes != 0) {
		file->read(buff, this->nb_kmers_bytes);
		load_big_endian(buff, this->nb_kmers_bytes, nb_kmers_in_block);
		check_nb_kmers(this->file, nb_kmers_in_block, this->max);
	}
	// 2 - Read the sequence
	size_t seq_size = nb_kmers_in_block + k - 1;
	size_t seq_bytes_needed = (seq_size + 3) / 4;
	this->file->read(seq, seq_bytes_needed);
	// 3 - Read the data.
	uint64_t data_bytes_used = data_size * nb_kmers_in_block;
	this->file->read(data, data_bytes_used);

	this->remaining_blocks -= 1;

	return nb_kmers_in_block;
}


uint64_t Section_Raw::read_compacted_sequence(uint8_t* seq_data) {
	check_not_closed(this);
	// Usual case: the whole block is in the read cache of the file
	const uint8_t * block = cached_bytes(this->file, this->nb_kmers_bytes);
	if (block != nullptr) {
		uint64_t nb_kmers_in_block = 1;
		if (nb_kmers_bytes != 0) {
			load_big_endian(block, this->nb_kmers_bytes, nb_kmers_in_block);
			check_nb_kmers(this->file, nb_kmers_in_block, this->max);
		}
		const size_t seq_bytes_needed = (nb_kmers_in_block + k - 1 + 3) / 4;
		const uint64_t data_bytes_used = data_size * nb_kmers_in_block;
		const uint64_t block_size = this->nb_kmers_bytes + seq_bytes_needed + data_bytes_used;
		if (cached_bytes(this->file, block_size) != nullptr) {
			copy_bytes(seq_data, block + this->nb_kmers_bytes, seq_bytes_needed + data_bytes_used);
			commit_read(this->file, block_size);
			this->remaining_blocks -= 1;
			return nb_kmers_in_block;
		}
	}

	uint8_t buff[8];
	uint64_t nb_kmers_in_block = 1;
	// 1 - Read the number of kmers in the sequence
	if (nb_kmers_bytes != 0) {
		file->read(buff, this->nb_kmers_bytes);
		load_big_endian(buff, this->nb_kmers_bytes, nb_kmers_in_block);
		check_nb_kmers(this->file, nb_kmers_in_block, this->max);
	}
	// 2 - Read the sequence
	size_t seq_size = nb_kmers_in_block + k - 1;
	size_t seq_bytes_needed = (seq_size + 3) / 4;
	uint64_t data_bytes_used = data_size * nb_kmers_in_block;
	this->file->read(seq_data, seq_bytes_needed + data_bytes_used);

	this->remaining_blocks -= 1;

	return nb_kmers_in_block;
}


void Section_Raw::copy(Kff_file * file) {
	const uint64_t max_nucl = this->k + this->max - 1;
	std::vector<uint8_t> seq_buffer((max_nucl + 3) / 4);
	std::vector<uint8_t> data_buffer(this->max * this->data_size);

	// Open the copy
	Section_Raw sr(file);
	// Copy the blocks not read yet
	while (this->remaining_blocks > 0) {
		// Read
		uint64_t size = this->read_compacted_sequence(seq_buffer.data(), data_buffer.data());
		// Rewrite
		sr.write_compacted_sequence(seq_buffer.data(), this->k + size - 1, data_buffer.data());
	}
	// Close the copy
	sr.close();
}


void Section_Raw::jump_sequence() {
	check_not_closed(this);
	uint8_t buff[8];
	uint64_t nb_kmers_in_block = 1;
	// 1 - Read the number of kmers in the sequence
	if (nb_kmers_bytes != 0) {
		file->read(buff, this->nb_kmers_bytes);
		load_big_endian(buff, this->nb_kmers_bytes, nb_kmers_in_block);
		check_nb_kmers(this->file, nb_kmers_in_block, this->max);
	}
	// 2 - Determine the sequence size
	size_t seq_size = nb_kmers_in_block + k - 1;
	size_t seq_bytes_needed = (seq_size + 3) / 4;
	// 3 - Determine the data size
	size_t data_bytes_used = data_size * nb_kmers_in_block;
	// 4 - Jumb over the 
	file->jump(seq_bytes_needed + data_bytes_used);
	this->remaining_blocks -= 1;
}


void Section_Raw::close() {
	if (this->file == nullptr)
		return;
	if (this->file->is_writer) {
		uint8_t buff[8];
		store_big_endian(buff, 8, this->nb_blocks);
		this->file->write_at(buff, 8, this->beginning + 1);
	}

	if (file->is_reader) {
		// Jump over remaining sequences of the section
		while (this->remaining_blocks > 0)
			this->jump_sequence();
	}

	Section::close();
}



// ----- Minimizer sequence section -----

Section_Minimizer::Section_Minimizer(Kff_file * file) : Section(file) {
	uint64_t k = section_variable(file, 'm', "k");
	uint64_t m = section_variable(file, 'm', "m");
	uint64_t max = section_variable(file, 'm', "max");
	uint64_t data_size = section_variable(file, 'm', "data_size");
	check_section_variables(file, 'm', k, m, max, data_size);

	this->nb_blocks = 0;
	this->remaining_blocks = 0;

	this->k = k;
	this->m = m;
	this->max = max;
	this->data_size = data_size;

	// Computes the number of bytes needed to store the number of kmers in each block
	uint64_t nb_bits = bits_for_values_below(max);
	this->nb_kmers_bytes = static_cast<uint8_t>(bytes_from_bit_array(nb_bits, 1));
	this->nb_bytes_mini = bytes_from_bit_array(2, m);
	uint64_t mini_pos_bits = bits_for_values_below(k + max - 1);
	this->mini_pos_bytes = static_cast<uint8_t>(bytes_from_bit_array(mini_pos_bits, 1));
	// Reading mode: the header of the section (type, minimizer, number of blocks) is in the file.
	// Checked before the allocation of the minimizer, whose size comes from the file.
	if (file->is_reader) {
		const uint64_t remaining = file->current_position < file->end_position ? file->end_position - file->current_position : 0;
		// 'm', the minimizer and the number of blocks (8 bytes)
		if (remaining < 1 + 8 or this->nb_bytes_mini > remaining - (1 + 8))
			throw_format_error(file, file->current_position, "'m' section with a minimizer of " + to_string(m)
				+ " nucleotides, longer than the file");
	}
	this->minimizer = new uint8_t[nb_bytes_mini];
	memset(this->minimizer, 0, nb_bytes_mini);

	try {
		if (file->is_reader) {
			this->read_section_header();
		}

		if (file->is_writer) {
			if (file->indexed)
				file->register_position('m');

			// Type, minimizer (written by write_minimizer()) and number of blocks (written by close())
			uint8_t header[1 + 255 + 8] = {'m'};
			if (this->nb_bytes_mini <= 255) {
				this->file->write(header, 1 + this->nb_bytes_mini + 8);
			} else {
				this->file->write(header, 1);
				const std::vector<uint8_t> zeros(this->nb_bytes_mini + 8, 0);
				this->file->write(zeros.data(), zeros.size());
			}
			file->section_open = true;
		}
	} catch (...) {
		// The destructor is not called when the constructor throws
		delete[] this->minimizer;
		throw;
	}
}

Section_Minimizer::~Section_Minimizer() {
	delete[] this->minimizer;
}

Section_Minimizer& Section_Minimizer::operator= ( Section_Minimizer && sm) {
	file = sm.file;
	sm.file = nullptr;
	beginning = sm.beginning;
	nb_blocks = sm.nb_blocks;

	m = sm.m;
	k = sm.k;
	max = sm.max;
	data_size = sm.data_size;

	this->remaining_blocks = sm.remaining_blocks;
	this->nb_kmers_bytes = sm.nb_kmers_bytes;
	this->mini_pos_bytes = sm.mini_pos_bytes;

	nb_bytes_mini = sm.nb_bytes_mini;
	std::swap(minimizer, sm.minimizer);

	return *this;
}

void Section_Minimizer::write_minimizer(const uint8_t * minimizer) {
	check_not_closed(this);
	this->file->write_at(minimizer, this->nb_bytes_mini, this->beginning+1);
}

uint32_t Section_Minimizer::read_section_header() {
	// Verify section type
	char type;
	this->file->read((uint8_t *)&type, 1);
	if (type != 'm')
		throw_format_error(this->file, this->beginning, "expected an 'm' section, found a section " + type_name(type));

	// Read the minimizer
	this->file->read(this->minimizer, this->nb_bytes_mini);

	// Read the number of following blocks
	uint8_t buff[8];
	this->file->read(buff, 8);
	load_big_endian(buff, 8, this->nb_blocks);
	this->remaining_blocks = this->nb_blocks;
	return nb_blocks;
}

void Section_Minimizer::write_compacted_sequence_without_mini(const uint8_t * seq, uint64_t seq_size, uint64_t mini_pos, const uint8_t * data_array) {
	check_not_closed(this);
	// seq_size nucleotides without the minimizer, seq_size + m with it
	check_block_size(this->file, seq_size + this->m, this->k, this->max, this->nb_kmers_bytes);
	check_mini_pos_to_write(this->file, mini_pos, seq_size + this->m, this->m);
	uint64_t nb_kmers = seq_size + m - k + 1;
	uint64_t seq_bytes_needed = bytes_from_bit_array(2, seq_size);
	uint64_t data_bytes_needed = bytes_from_bit_array(data_size*8, nb_kmers);

	// Usual case: the block is written at once in the buffer of the file
	const uint64_t block_size = this->nb_kmers_bytes + this->mini_pos_bytes + seq_bytes_needed + data_bytes_needed;
	uint8_t * block = buffer_space(this->file, block_size);
	if (block != nullptr) {
		store_big_endian(block, this->nb_kmers_bytes, nb_kmers);
		block += this->nb_kmers_bytes;
		store_big_endian(block, this->mini_pos_bytes, mini_pos);
		block += this->mini_pos_bytes;
		if (seq_bytes_needed > 0)
			copy_bytes(block, seq, seq_bytes_needed);
		if (data_bytes_needed > 0)
			copy_bytes(block + seq_bytes_needed, data_array, data_bytes_needed);
		commit_write(this->file, block_size);
		this->nb_blocks += 1;
		return;
	}

	uint8_t buff[8];
	// 1 - Write nb kmers
	store_big_endian(buff, this->nb_kmers_bytes, nb_kmers);
	file->write(buff, this->nb_kmers_bytes);
	// 2 - Write minimizer position
	store_big_endian(buff, this->mini_pos_bytes, mini_pos);
	file->write(buff, this->mini_pos_bytes);
	// 3 - Write sequence with chopped minimizer
	this->file->write(seq, seq_bytes_needed);
	// 4 - Write data
	this->file->write(data_array, data_bytes_needed);

	this->nb_blocks += 1;
}

KFF_ALWAYS_INLINE uint64_t Section_Minimizer::read_without_mini(uint8_t* seq, uint8_t* data, uint64_t & mini_pos) {
	check_not_closed(this);
	// Usual case: the whole block is in the read cache of the file
	const uint8_t * block = cached_bytes(this->file, this->nb_kmers_bytes + this->mini_pos_bytes);
	if (block != nullptr) {
		uint64_t nb_kmers_in_block = 1;
		if (nb_kmers_bytes != 0) {
			load_big_endian(block, this->nb_kmers_bytes, nb_kmers_in_block);
			check_nb_kmers(this->file, nb_kmers_in_block, this->max);
		}
		const size_t seq_bytes_needed = bytes_from_bit_array(2, nb_kmers_in_block + k - m - 1);
		const uint64_t data_bytes_needed = bytes_from_bit_array(data_size*8, nb_kmers_in_block);
		const uint64_t block_size = this->nb_kmers_bytes + this->mini_pos_bytes + seq_bytes_needed + data_bytes_needed;
		if (cached_bytes(this->file, block_size) != nullptr) {
			block += this->nb_kmers_bytes;
			load_big_endian(block, this->mini_pos_bytes, mini_pos);
			check_mini_pos(this->file, mini_pos, nb_kmers_in_block + this->k - 1, this->m);
			block += this->mini_pos_bytes;
			copy_bytes(seq, block, seq_bytes_needed);
			copy_bytes(data, block + seq_bytes_needed, data_bytes_needed);
			commit_read(this->file, block_size);
			this->remaining_blocks -= 1;
			return nb_kmers_in_block;
		}
	}

	uint8_t buff[8];
	uint64_t nb_kmers_in_block = 1;
	// 1 - Read the number of kmers in the sequence
	if (nb_kmers_bytes != 0) {
		file->read(buff, this->nb_kmers_bytes);
		load_big_endian(buff, this->nb_kmers_bytes, nb_kmers_in_block);
		check_nb_kmers(this->file, nb_kmers_in_block, this->max);
	}
	// 2 - Read the minimizer position
	file->read(buff, this->mini_pos_bytes);
	load_big_endian(buff, this->mini_pos_bytes, mini_pos);
	check_mini_pos(this->file, mini_pos, nb_kmers_in_block + this->k - 1, this->m);
	// 3 - Read the sequence
	size_t seq_size = nb_kmers_in_block + k - m - 1;
	size_t seq_bytes_needed = bytes_from_bit_array(2, seq_size);
	file->read(seq, seq_bytes_needed);
	// 4 - Read the data
	uint64_t data_bytes_needed = bytes_from_bit_array(data_size*8, nb_kmers_in_block);
	file->read(data, data_bytes_needed);

	this->remaining_blocks -= 1;
	return nb_kmers_in_block;
}

KFF_ALWAYS_INLINE uint64_t Section_Minimizer::read_without_mini(uint8_t* seq_data, uint64_t & mini_pos) {
	check_not_closed(this);
	// Usual case: the whole block is in the read cache of the file
	const uint8_t * block = cached_bytes(this->file, this->nb_kmers_bytes + this->mini_pos_bytes);
	if (block != nullptr) {
		uint64_t nb_kmers_in_block = 1;
		if (nb_kmers_bytes != 0) {
			load_big_endian(block, this->nb_kmers_bytes, nb_kmers_in_block);
			check_nb_kmers(this->file, nb_kmers_in_block, this->max);
		}
		const size_t seq_bytes_needed = bytes_from_bit_array(2, nb_kmers_in_block + k - m - 1);
		const uint64_t data_bytes_needed = bytes_from_bit_array(data_size*8, nb_kmers_in_block);
		const uint64_t block_size = this->nb_kmers_bytes + this->mini_pos_bytes + seq_bytes_needed + data_bytes_needed;
		if (cached_bytes(this->file, block_size) != nullptr) {
			block += this->nb_kmers_bytes;
			load_big_endian(block, this->mini_pos_bytes, mini_pos);
			check_mini_pos(this->file, mini_pos, nb_kmers_in_block + this->k - 1, this->m);
			copy_bytes(seq_data, block + this->mini_pos_bytes, seq_bytes_needed + data_bytes_needed);
			commit_read(this->file, block_size);
			this->remaining_blocks -= 1;
			return nb_kmers_in_block;
		}
	}

	uint8_t buff[8];
	uint64_t nb_kmers_in_block = 1;
	// 1 - Read the number of kmers in the sequence
	if (nb_kmers_bytes != 0) {
		file->read(buff, this->nb_kmers_bytes);
		load_big_endian(buff, this->nb_kmers_bytes, nb_kmers_in_block);
		check_nb_kmers(this->file, nb_kmers_in_block, this->max);
	}
	// 2 - Read the minimizer position
	file->read(buff, this->mini_pos_bytes);
	load_big_endian(buff, this->mini_pos_bytes, mini_pos);
	check_mini_pos(this->file, mini_pos, nb_kmers_in_block + this->k - 1, this->m);
	// 3 - Read the sequence + data
	size_t seq_size = nb_kmers_in_block + k - m - 1;
	size_t seq_bytes_needed = bytes_from_bit_array(2, seq_size);
	uint64_t data_bytes_needed = bytes_from_bit_array(data_size*8, nb_kmers_in_block);
	file->read(seq_data, seq_bytes_needed + data_bytes_needed);

	this->remaining_blocks -= 1;
	return nb_kmers_in_block;
}

uint64_t Section_Minimizer::read_compacted_sequence_without_mini(uint8_t* seq, uint8_t* data, uint64_t & mini_pos) {
	return this->read_without_mini(seq, data, mini_pos);
}

uint64_t Section_Minimizer::read_compacted_sequence_without_mini(uint8_t* seq_data, uint64_t & mini_pos) {
	return this->read_without_mini(seq_data, mini_pos);
}

void Section_Minimizer::copy(Kff_file * file) {
	const uint64_t max_nucl = this->k + this->max - 1;
	std::vector<uint8_t> seq_buffer((max_nucl + 3) / 4);
	std::vector<uint8_t> data_buffer(this->max * this->data_size);
	uint64_t mini_pos = 0;

	// Open the copy
	Section_Minimizer sm(file);
	sm.write_minimizer(this->minimizer);

	// Copy the blocks not read yet
	while (this->remaining_blocks > 0) {
		// Read
		uint64_t size = this->read_compacted_sequence_without_mini(seq_buffer.data(), data_buffer.data(), mini_pos);
		// Rewrite
		sm.write_compacted_sequence_without_mini(seq_buffer.data(), this->k + size - 1 - this->m, mini_pos, data_buffer.data());
	}
	// Close the copy
	sm.close();
}

void Section_Minimizer::jump_sequence() {
	check_not_closed(this);
	uint64_t nb_kmers_in_block = 1;
	uint8_t buff[8];
	// 1 - Read the number of kmers in the sequence
	if (nb_kmers_bytes != 0) {
		file->read(buff, this->nb_kmers_bytes);
		// 2 - Convert from big endian
		load_big_endian(buff, this->nb_kmers_bytes, nb_kmers_in_block);
		check_nb_kmers(this->file, nb_kmers_in_block, this->max);
	}
	// 3 - Determine the sequence size
	size_t seq_size = nb_kmers_in_block + k - m - 1;
	size_t seq_bytes_needed = (seq_size + 3) / 4;
	// 3 - Determine the data size
	size_t data_bytes_used = data_size * nb_kmers_in_block;
	// 4 - Jumb over the 
	file->jump((int64_t)(this->mini_pos_bytes + seq_bytes_needed + data_bytes_used));

	this->remaining_blocks -= 1;
}



/* Similar to the previous function but on the right */
static void rightshift8(uint8_t * bitarray, size_t length, size_t bitshift) {
	assert(bitshift < 8);

	if (length > 0) {
		for (uint64_t i=length-1 ; i>0 ; i--) {
			bitarray[i] = (bitarray[i-1] << (8-bitshift)) | (bitarray[i] >> bitshift);
		}
		bitarray[0] >>= bitshift;
	}
}


/* Copies the sequence seq (seq_size nucleotides, right aligned) without its m nucleotides of
 * minimizer starting at mini_pos into no_mini: bytes_from_bit_array(2, seq_size - m) bytes, right
 * aligned with null padding bits. */
static void remove_minimizer(uint8_t * no_mini, const uint8_t * seq, uint64_t seq_size, uint64_t mini_pos, uint64_t m) {
	const uint64_t no_mini_size = seq_size - m;

	if (seq_size <= 32) {
		// Short sequences: 64 bits arithmetic (all the bytes are written)
		const uint64_t suffix_size = seq_size - mini_pos - m;
		const uint64_t full = load_nucleotides(seq, seq_size);
		const uint64_t suffix = full & (shift_nucleotides(1, suffix_size) - 1);
		const uint64_t prefix = mini_pos == 0 ? 0 : full >> (2 * (suffix_size + m));
		store_nucleotides(no_mini, no_mini_size, shift_nucleotides(prefix, suffix_size) | suffix);
	} else {
		// Prefix then suffix of the minimizer (copy_nucleotides needs null bytes)
		memset(no_mini, 0, bytes_from_bit_array(2, no_mini_size));
		const uint64_t seq_offset = (4 - seq_size % 4) % 4;
		const uint64_t no_mini_offset = (4 - no_mini_size % 4) % 4;
		copy_nucleotides(no_mini, no_mini_offset, seq, seq_offset, mini_pos);
		copy_nucleotides(no_mini, no_mini_offset + mini_pos, seq, seq_offset + mini_pos + m, seq_size - mini_pos - m);
	}
}


void Section_Minimizer::write_compacted_sequence(const uint8_t * seq, uint64_t seq_size, uint64_t mini_pos, const uint8_t * data_array) {
	check_not_closed(this);
	check_block_size(this->file, seq_size, this->k, this->max, this->nb_kmers_bytes);
	check_mini_pos_to_write(this->file, mini_pos, seq_size, this->m);
	const uint64_t no_mini_size = seq_size - m;
	const uint64_t nb_kmers = no_mini_size + m - k + 1;
	const uint64_t seq_bytes_needed = bytes_from_bit_array(2, no_mini_size);
	const uint64_t data_bytes_needed = bytes_from_bit_array(data_size*8, nb_kmers);

	// Usual case: the block is written at once in the buffer of the file, the sequence without
	// its minimizer directly at its place
	const uint64_t block_size = this->nb_kmers_bytes + this->mini_pos_bytes + seq_bytes_needed + data_bytes_needed;
	uint8_t * block = buffer_space(this->file, block_size);
	if (block != nullptr) {
		store_big_endian(block, this->nb_kmers_bytes, nb_kmers);
		block += this->nb_kmers_bytes;
		store_big_endian(block, this->mini_pos_bytes, mini_pos);
		block += this->mini_pos_bytes;
		remove_minimizer(block, seq, seq_size, mini_pos, this->m);
		if (data_bytes_needed > 0)
			copy_bytes(block + seq_bytes_needed, data_array, data_bytes_needed);
		commit_write(this->file, block_size);
		this->nb_blocks += 1;
		return;
	}

	// The sequence is copied without its minimizer, right aligned with null padding bits
	this->nucleotide_buffer.assign(seq_bytes_needed + 1, 0);
	uint8_t * no_mini = this->nucleotide_buffer.data();
	remove_minimizer(no_mini, seq, seq_size, mini_pos, this->m);

	// Write the compacted sequence into file.
	this->write_compacted_sequence_without_mini(no_mini, no_mini_size, mini_pos, data_array);
}


void Section_Minimizer::add_minimizer(uint64_t nb_kmer, uint8_t * seq, uint64_t mini_pos) {
	const uint64_t seq_size = nb_kmer + k - 1;
	const uint64_t seq_bytes = bytes_from_bit_array(2, seq_size);
	const uint64_t no_mini_size = seq_size - m;

	if (seq_size <= 32) {
		// Short sequences: 64 bits arithmetic
		const uint64_t suffix_size = no_mini_size - mini_pos;
		const uint64_t no_mini = load_nucleotides(seq, no_mini_size);
		const uint64_t suffix = no_mini & (shift_nucleotides(1, suffix_size) - 1);
		const uint64_t prefix = mini_pos == 0 ? 0 : no_mini >> (2 * suffix_size);
		const uint64_t mini = load_nucleotides(this->minimizer, m);
		const uint64_t full = shift_nucleotides(prefix, suffix_size + m) | shift_nucleotides(mini, suffix_size) | suffix;
		store_nucleotides(seq, seq_size, full);
		return;
	}

	// Padding nucleotides of the result, of the input and of the minimizer
	const uint64_t seq_offset = (4 - seq_size % 4) % 4;
	const uint64_t no_mini_offset = (4 - no_mini_size % 4) % 4;
	const uint64_t mini_offset = (4 - m % 4) % 4;

	// The full sequence is built right aligned with null padding bits
	this->nucleotide_buffer.assign(seq_bytes, 0);
	uint8_t * full = this->nucleotide_buffer.data();
	copy_nucleotides(full, seq_offset, seq, no_mini_offset, mini_pos);
	copy_nucleotides(full, seq_offset + mini_pos, this->minimizer, mini_offset, m);
	copy_nucleotides(full, seq_offset + mini_pos + m, seq, no_mini_offset + mini_pos, no_mini_size - mini_pos);
	memcpy(seq, full, seq_bytes);
}



uint64_t Section_Minimizer::read_compacted_sequence(uint8_t* seq, uint8_t* data) {
	// Read the block
	uint64_t mini_pos;
	uint64_t nb_kmers_in_block = this->read_without_mini(seq, data, mini_pos);
	this->add_minimizer(nb_kmers_in_block, seq, mini_pos);
	
	return nb_kmers_in_block;
}

uint64_t Section_Minimizer::read_compacted_sequence(uint8_t* seq_data) {
	// Read the block
	uint64_t mini_pos;
	uint64_t nb_kmers_in_block = this->read_without_mini(seq_data, mini_pos);
	
	// Determine the number of new bytes needed for minimizer insertion
	uint64_t seq_size_nucls = k - m + nb_kmers_in_block - 1;
	uint64_t free_nucls = (4 - seq_size_nucls) % 4;
	uint64_t bytes_needed = (m - free_nucls + 3) / 4;
	
	if (bytes_needed > 0)
	{
		// Move the data to the right to have the hole needed for minimizer insertion
		uint64_t seq_size_bytes = (seq_size_nucls + 3) / 4;
		uint64_t data_size_bytes = data_size * nb_kmers_in_block;
		for (size_t i=0 ; i<data_size_bytes ; i++)
		{
			// Shift the ith byte to "byte_needed" bytes on the right
			size_t byte_idx = seq_size_bytes + data_size_bytes - 1 - i;
			seq_data[byte_idx + bytes_needed] = seq_data[byte_idx];
			seq_data[byte_idx] = 0;
		}
	}

	// Insert minimizer
	this->add_minimizer(nb_kmers_in_block, seq_data, mini_pos);
	
	return nb_kmers_in_block;
}

void Section_Minimizer::close() {
	if (this->file == nullptr)
		return;
	if (file->is_writer) {
		uint8_t tmp[8];
		store_big_endian(tmp, 8, this->nb_blocks);
		this->file->write_at(tmp, 8, this->beginning + 1 + (int64_t)this->nb_bytes_mini);
	}

	if (file->is_reader) {
		// Jump over remaining sequences of the section
		while (this->remaining_blocks > 0)
			this->jump_sequence();
	}

	Section::close();
}





// -------- Start of the high level API -----------

Kff_reader::Kff_reader(const std::string & filename)
	: current_seq_nucleotides(0), current_seq_bytes(0), current_seq_kmers(0), remaining_kmers(0),
	  remaining_blocks(0), failed(false), k(0), data_size(0), max(0), file(nullptr) {
	this->file = new Kff_file(filename, "r");
	try {
		// Reads the variables of the first section with blocks
		this->has_next();
	} catch (...) {
		// The destructor is not called when the constructor throws
		this->current_section.reset();
		delete this->file;
		throw;
	}
}

Kff_reader::~Kff_reader() {
	// The section refers to the file: it is destroyed first
	this->current_section.reset();
	delete this->file;
}

Kff_reader::Kff_reader(Kff_reader && other) noexcept
	: current_seq_nucleotides(0), current_seq_bytes(0), current_seq_kmers(0), remaining_kmers(0),
	  remaining_blocks(0), failed(false), k(0), data_size(0), max(0), file(nullptr) {
	this->swap(other);
}

Kff_reader & Kff_reader::operator=(Kff_reader && other) noexcept {
	if (this != &other) {
		// The file of this reader is closed at the end of the function, with released
		Kff_reader released(std::move(other));
		this->swap(released);
	}
	return *this;
}

void Kff_reader::swap(Kff_reader & other) noexcept {
	using std::swap;
	swap(this->kmer_buffer, other.kmer_buffer);
	swap(this->block_buffer, other.block_buffer);
	for (size_t i=0 ; i<3 ; i++)
		swap(this->shift_buffers[i], other.shift_buffers[i]);
	swap(this->current_seq_nucleotides, other.current_seq_nucleotides);
	swap(this->current_seq_bytes, other.current_seq_bytes);
	swap(this->current_seq_kmers, other.current_seq_kmers);
	swap(this->remaining_kmers, other.remaining_kmers);
	swap(this->current_section, other.current_section);
	swap(this->remaining_blocks, other.remaining_blocks);
	swap(this->failed, other.failed);
	swap(this->k, other.k);
	swap(this->data_size, other.data_size);
	swap(this->max, other.max);
	swap(this->file, other.file);
}

void Kff_reader::read_until_first_section_block() {
	while (not this->current_section) {
		// Jump over the metadata before the first section (the end can be just after them)
		this->file->complete_header();
		if (this->file->tellp() >= this->file->end_position) {
			break;
		}

		char section_type = file->read_section_type();
		// Variables of the next sections (file->global_vars)
		if (section_type == 'v') {
			Section_GV gvs(file);
			this->read_variables();
		}
		// Index sections are not needed to enumerate the kmers: jump over them
		// without loading their content.
		else if (section_type == 'i') {
			uint8_t buff[9];
			file->read(buff, 9);
			uint64_t nb_entries = 0;
			load_big_endian(buff + 1, 8, nb_entries);
			// Entries of 9 bytes, then the position of the next index section (8 bytes)
			if (nb_entries > (file->end_position - file->tellp()) / 9)
				throw_format_error(file, file->tellp() - 9, "index section of " + to_string(nb_entries) + " entries, longer than the file");
			file->jump(9 * nb_entries + 8);
		} else {
			this->current_section.reset(Block_section_reader::construct_section(file));
			if (not this->current_section)
				throw_format_error(file, file->tellp(), "unknown section type " + type_name(section_type));
			this->remaining_blocks = this->current_section->nb_blocks;
			// Sections without block are skipped
			if (this->remaining_blocks == 0)
				this->current_section.reset();
			else
				this->size_buffers();
		}
	}
}

/* Variables of the 'v' section just read, as in version 1.1: k, max and data_size take the values
 * it declares. A section that declares max without data_size is read with data_size = 0, as
 * version 1.1 did (the specification requires data_size). */
void Kff_reader::read_variables() {
	std::unordered_map<std::string, uint64_t> & vars = this->file->global_vars;
	if (vars.count("max") > 0 and vars.count("data_size") == 0)
		vars["data_size"] = 0;
	auto it = vars.find("k");
	if (it != vars.end())
		this->k = it->second;
	it = vars.find("max");
	if (it != vars.end())
		this->max = it->second;
	it = vars.find("data_size");
	if (it != vars.end())
		this->data_size = it->second;
}

/* The section of blocks that starts (its variables are checked): the buffers grow to hold its
 * largest block. They are allocated before any change, so that the reader is unchanged if an
 * allocation fails. */
void Kff_reader::size_buffers() {
	const Block_section_reader & section = *this->current_section;
	// max kmers: k + max - 1 nucleotides
	const uint64_t seq_max_bytes = bytes_from_bit_array(2, section.max + section.k - 1);
	const uint64_t block_bytes = seq_max_bytes + section.data_size * section.max;
	const uint64_t kmer_bytes = section.k / 4 + 1;

	std::vector<uint8_t> block, kmer, shifted[3];
	if (this->block_buffer.size() < block_bytes)
		block.assign(block_bytes, 0);
	if (this->kmer_buffer.size() < kmer_bytes)
		kmer.assign(kmer_bytes, 0);
	for (size_t i=0 ; i<3 ; i++)
		if (this->shift_buffers[i].size() < seq_max_bytes)
			shifted[i].assign(seq_max_bytes, 0);

	// No exception from here
	if (not block.empty())
		this->block_buffer.swap(block);
	if (not kmer.empty())
		this->kmer_buffer.swap(kmer);
	for (size_t i=0 ; i<3 ; i++)
		if (not shifted[i].empty())
			this->shift_buffers[i].swap(shifted[i]);
	this->k = section.k;
	this->max = section.max;
	this->data_size = section.data_size;
}

/* After an exception, the position of the reader in the file is unknown: it cannot be used */
[[noreturn]] KFF_COLD static void throw_unusable_reader(const Kff_file * file) {
	if (file == nullptr)
		throw kff::UsageError("kff-cpp-api: use of a Kff_reader moved to another one");
	throw_usage_error(file, "the reader cannot be used after an error");
}

// Called for each kmer: inlined, the error is out of line
KFF_ALWAYS_INLINE void Kff_reader::check_usable() const {
	if (this->failed or this->file == nullptr)
		throw_unusable_reader(this->file);
}


void Kff_reader::read_next_block() {
	// Read from the file
	uint8_t * block = this->block_buffer.data();
	current_seq_kmers = remaining_kmers = current_section->read_compacted_sequence(block);
	current_seq_nucleotides = remaining_kmers + this->k - 1;
	current_seq_bytes = bytes_from_bit_array(2, current_seq_nucleotides);

	// Copies of the sequence shifted to the right by 1, 2 and 3 nucleotides (only the shifts
	// needed by the kmers of the block)
	for (uint64_t shift=1 ; shift<min((uint64_t)4, remaining_kmers) ; shift++) {
		uint8_t * shifted = this->shift_buffers[shift - 1].data();
		memcpy(shifted, block, current_seq_bytes);
		rightshift8(shifted, current_seq_bytes, 2 * shift);
	}
}

/* A block is finished: the section is released after its last block */
void Kff_reader::end_of_block() {
	this->remaining_blocks -= 1;
	if (this->remaining_blocks == 0)
		this->current_section.reset();
}

bool Kff_reader::has_next() {
	this->check_usable();
	// Kmers of the current block not returned yet. The block is already read: the position in
	// the file can be the end of the file when there is no footer.
	if (this->remaining_kmers > 0)
		return true;
	// Next section that contains blocks
	if (not this->current_section) {
		try {
			this->read_until_first_section_block();
		} catch (...) {
			this->failed = true;
			throw;
		}
	}
	return (bool)this->current_section;
}

uint64_t Kff_reader::next_block(uint8_t* & sequence, uint8_t* & data) {
	// Verify the ability to find another kmer in the file.
	if (not this->has_next()) {
		sequence = nullptr;
		data = nullptr;
		return 0;
	}
	// The arrays are given by the caller (unlike next_kmer())
	if (sequence == nullptr or (data == nullptr and this->data_size > 0))
		throw_usage_error(this->file, "next_block() needs arrays allocated by the caller for the sequence and the data of the block");

	// Rest of a block whose first kmers were returned by next_kmer()
	if (this->remaining_kmers > 0) {
		const uint64_t nb_kmers = this->remaining_kmers;
		const uint64_t first_kmer = this->current_seq_kmers - nb_kmers;
		const uint64_t nb_nucleotides = nb_kmers + this->k - 1;
		// Right aligned sequences: padding nucleotides at the beginning of the first byte
		const uint64_t block_padding = (4 - this->current_seq_nucleotides % 4) % 4;
		const uint64_t padding = (4 - nb_nucleotides % 4) % 4;
		memset(sequence, 0, bytes_from_bit_array(2, nb_nucleotides));
		copy_nucleotides(sequence, padding, this->block_buffer.data(), block_padding + first_kmer, nb_nucleotides);
		const uint64_t data_bytes = nb_kmers * this->data_size;
		if (data_bytes > 0)
			memcpy(data, this->block_buffer.data() + this->current_seq_bytes + first_kmer * this->data_size, data_bytes);
		this->remaining_kmers = 0;
		this->end_of_block();
		return nb_kmers;
	}

	uint64_t nb_kmers = 0;
	try {
		nb_kmers = current_section->read_compacted_sequence(sequence, data);
	} catch (...) {
		this->failed = true;
		throw;
	}
	this->end_of_block();
	return nb_kmers;
}

bool Kff_reader::next_kmer(uint8_t* & kmer, uint8_t* & data) {
	// Verify the ability to find another kmer in the file.
	if (not this->has_next()) {
		kmer = nullptr;
		data = nullptr;
		return false;
	}

	// Load the next block
	if (remaining_kmers == 0) {
		try {
			read_next_block();
		} catch (...) {
			this->failed = true;
			throw;
		}
	}

	// The kmer ends on a byte boundary in the sequence shifted by right_shift nucleotides
	const uint64_t right_shift = (remaining_kmers - 1) % 4;
	const uint64_t prefix_offset = (4 - (current_seq_nucleotides % 4)) % 4;
	const uint64_t kmer_idx = current_seq_kmers - remaining_kmers;

	const uint64_t start_nucl = prefix_offset + right_shift + kmer_idx;
	const uint64_t start_byte = start_nucl / 4;
	const uint64_t end_nucl = start_nucl + this->k - 1;
	const uint64_t end_byte = end_nucl / 4;

	const uint8_t * sequence = right_shift == 0 ? this->block_buffer.data() : this->shift_buffers[right_shift - 1].data();
	memcpy(this->kmer_buffer.data(), sequence + start_byte, end_byte - start_byte + 1);
	kmer = this->kmer_buffer.data();
	data = this->block_buffer.data() + current_seq_bytes + kmer_idx * this->data_size;

	remaining_kmers -= 1;
	if (remaining_kmers == 0)
		this->end_of_block();

	return true;
}


uint64_t Kff_reader::get_var(const string & name) const {
	const auto it = file->global_vars.find(name);
	if (it == file->global_vars.end())
		throw_usage_error(file, "the variable " + name + " is not defined (see has_var())");
	return it->second;
}


bool Kff_reader::has_var(const string & name) const {
	return file->global_vars.find(name) != file->global_vars.end();
}


uint8_t * Kff_reader::get_encoding() {
	return file->encoding;
}












