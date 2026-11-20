/**
 * @file kff_io.hpp
 *
 * @brief Reading and writing of KFF files (k-mer file format).
 *
 * The format is described in https://github.com/Kmer-File-Format/kff-reference. This library
 * offers two levels:
 * - high level, Kff_reader: enumerates the kmers of a file and their data, one by one or block
 *   by block, without knowing its sections;
 * - low level, Kff_file and the sections: reads and writes the header, the sections of variables
 *   ('v', Section_GV), of raw sequences ('r', Section_Raw), of minimizer sequences ('m',
 *   Section_Minimizer) and the index ('i', Section_Index). Kff_file adds the index and the
 *   footer when a written file is closed.
 *
 * Representation of the sequences:
 * - 2 bits per nucleotide, with the encoding of the header of the file (Kff_file::encoding,
 *   Kff_reader::get_encoding(): values of A, C, G and T, by default A=0 C=1 G=3 T=2);
 * - the first nucleotide in the 2 high bits of the first byte, then in order;
 * - right aligned: a sequence of n nucleotides takes (n + 3) / 4 bytes and its 4 * bytes - n
 *   padding nucleotides are at the beginning of the first byte (they are 0 in the sequences
 *   returned by the library).
 *
 * A block stores n consecutive kmers, from 1 to max, as a sequence of n + k - 1 nucleotides and
 * n * data_size bytes of data. k, max, data_size (and m for the minimizer sections) are variables
 * declared in the 'v' section that precedes the sections of blocks: a buffer for the sequences
 * of a section needs (k + max - 1 + 3) / 4 bytes, a buffer for its data max * data_size bytes.
 *
 * Errors: see namespace kff. Threads: the objects share no state, each object must be used by
 * one thread at a time. Lifetimes: a section keeps a pointer to its Kff_file, which must outlive
 * it.
 *
 * Version of the library: KFF_API_VERSION_MAJOR.KFF_API_VERSION_MINOR. The library is compiled in
 * C++17, this header only needs C++11.
 *
 * @author Yoann Dufresne
 * Contact: yoann.dufresne@univ-lille.fr
 */

#ifndef KFF_IO
#define KFF_IO

#include <cstdint>
#include <fstream>
#include <map>
#include <memory>
#include <stdexcept>
#include <string>
#include <unordered_map>
#include <vector>

#ifdef _WIN32
#include <iso646.h>
// Name used by former versions of the library and kept for the code that uses it. Deprecated:
// it will be removed in version 2.
using uint = unsigned long;
#endif


// Version of the KFF format written in the files. The files of a higher version are not read.
#define KFF_FORMAT_VERSION_MAJOR 1
#define KFF_FORMAT_VERSION_MINOR 0
// Version of this library (kff-cpp-api). The version of the CMake project is read here.
#define KFF_API_VERSION_MAJOR 1
#define KFF_API_VERSION_MINOR 2
// Former names of the version of the format, kept for the existing code
#define KFF_VERSION_MAJOR KFF_FORMAT_VERSION_MAJOR
#define KFF_VERSION_MINOR KFF_FORMAT_VERSION_MINOR


/**
 * Errors of the library.
 *
 * Every error is reported by an exception derived from kff::Error, itself derived from
 * std::runtime_error: catch kff::Error to handle them all. The message (what()) starts with the
 * name of the file concerned. The library never stops the program and never writes on the
 * standard output or error, with one exception: a destructor cannot throw, so the destructor of
 * Kff_file reports on stderr the error of the closing it does when close() was not called.
 *
 * After an exception, the object that threw can be destroyed. A section or a file that reported
 * a FormatError should not be read further: its position in the file is undefined.
 */
namespace kff {

/** Base class of all the exceptions thrown by the library. */
class Error : public std::runtime_error {
public:
	explicit Error(const std::string & message) : std::runtime_error(message) {}
};

/**
 * The content of the file is not valid KFF: missing signature, newer version of the format,
 * invalid encoding, unknown section type, value out of the bounds of the format, truncated
 * file...
 */
class FormatError : public Error {
public:
	explicit FormatError(const std::string & message) : Error(message) {}
};

/** The system could not open, create, read or write the file. */
class IoError : public Error {
public:
	explicit IoError(const std::string & message) : Error(message) {}
};

/**
 * The library was used in a way it does not allow: reading a file opened for writing, metadata
 * written after a section, missing variable before a section, sequence shorter than k, section
 * left open...
 */
class UsageError : public Error {
public:
	explicit UsageError(const std::string & message) : Error(message) {}
};

} // namespace kff

class Section_GV;
class Section_Raw;
class Section_Minimizer;
class Section_Index;
class Kff_reader;


/**
 * A KFF file, opened for reading ("r") or for writing ("w"): the base of the low level API.
 *
 * Writing, in this order:
 * 1. Kff_file file(name, "w");
 * 2. optional: write_encoding(), set_uniqueness(), set_canonicity() (at any time), then
 *    write_metadata() (before the first section);
 * 3. sections: a Section_GV that declares the variables (k, max, data_size, m), then the
 *    Section_Raw or Section_Minimizer that use them. One section is open at a time: close each
 *    one (close()) before opening the next;
 * 4. file.close(): writes the index of the sections and the footer (unless
 *    set_indexation(false)), then the final signature. Call it explicitly to get its errors as
 *    exceptions: the destructor closes a file left open, and only reports its errors on stderr.
 * The bytes are kept in a buffer of up to 1 MB and the file is created on the disk when the
 * buffer is full or when the file is closed.
 *
 * Reading: the constructor reads the header (version, encoding, flags, size of the metadata),
 * the footer and the index. read_metadata() reads the metadata, read_section_type() gives the
 * type of the next section ('v', 'i', 'r', 'm'), to open with the matching Section_* class, until
 * tellp() reaches end_position.
 *
 * The members not documented as part of the interface are the internal state of the object:
 * do not modify them.
 */
class Kff_file {
public:
	// ----- Internal state (not part of the interface) -----
	std::fstream fs;
	uint64_t current_position;

	bool writing_started;
	uint8_t * file_buffer;
	uint64_t file_size;
	uint64_t buffer_size;
	uint64_t max_buffer_size;
	uint64_t next_free;
	bool delete_on_destruction;

	bool tmp_closed;
	// A section opened for writing is not closed yet: no other section can be opened, and the
	// file cannot be closed (it is discarded if it is destroyed in this state)
	bool section_open = false;

	/** Reads the encoding of the header in the encoding member. */
	void read_encoding();

	void write_footer();
	void footer_discovery();
	void index_discovery();
	void read_index(int64_t position);

	// Read cache (reading mode): cache of the part of the file stored on disk. Reads and jumps are
	// done in memory, the stream is only used to refill the cache.
	std::vector<uint8_t> read_cache;
	// Position in the file of the first byte of the cache, and valid bytes
	uint64_t read_cache_start = 0;
	uint64_t read_cache_size = 0;
	/** Reads size bytes at position from the file on disk */
	void disk_read(uint8_t * bytes, uint64_t size, uint64_t position);
	/** Loads the cache from position */
	void fill_read_cache(uint64_t position);
	/** Read path when the bytes are not all in the cache */
	void read_uncached(uint8_t * bytes, uint64_t size);
	/** Byte at the current position (0 at the end of the file), the position is not changed */
	uint8_t peek_byte();

public:
	// ----- Content of the header (read when the file is opened for reading) -----
	std::string filename;
	/** Version of the format of the file (reading mode). */
	uint8_t major_version;
	uint8_t minor_version;
	/** Flags of the header (reading mode): each kmer is present once, and not with its reverse
	 * complement. Set them with set_uniqueness() and set_canonicity() in writing mode. */
	bool uniqueness;
	bool canonicity;

	/** The header is complete (metadata read, skipped or written): the sections can start. */
	bool header_over;
	bool footer_discovery_ended;

	/** Reading mode: position of the final signature, the end of the sections. */
	uint64_t end_position;

	/** Mode of the file. Both are false once the file is closed. */
	bool is_writer;
	bool is_reader;

	/** Reading mode: the footer ('v' section at the end of the file), nullptr if absent. Owned by
	 * the file. Its variable first_index is the position of the first index section. */
	Section_GV * footer;
	/** Reading mode: the index sections of the file (from the footer or at the beginning of the
	 * file), owned by the file. */
	std::vector<Section_Index *> index;

	/** Writing mode: an index of the sections and a footer are written by close(). */
	bool indexed;
	/** Writing mode: start positions and types of the sections, for the index (internal). */
	std::map<int64_t, char> section_positions;

	/** 2-bit values of A, C, G and T (default A=0 C=1 G=3 T=2). */
	uint8_t encoding[4] = {0, 1, 3, 2};

	/** Reading mode: size in bytes of the metadata of the header. */
	uint32_t metadata_size = 0;

	/** Variables of the current scope: those of the last 'v' section read or written (each 'v'
	 * section replaces the variables of the previous one). */
	std::unordered_map<std::string, uint64_t> global_vars;

	// ----- Opening and closing -----
	/**
	 * Opens a file.
	 *
	 * @param filename Path of the file. In writing mode, its directory must exist; the file is
	 * created (replaced if it exists) when the first bytes are saved on the disk.
	 * @param mode "r" to read (only the first character is used), "w" to write.
	 * @throws kff::UsageError unknown mode.
	 * @throws kff::IoError the file cannot be opened for reading.
	 * @throws kff::FormatError the file is not a valid KFF file (signatures, version, encoding,
	 * footer, index).
	 */
	Kff_file(const std::string & filename, const std::string & mode);
	/**
	 * Opens again the file given to the constructor, from its beginning, in the given mode. A file
	 * closed with close(false) can be read from memory this way.
	 *
	 * @param mode "r" to read, "w" to write (replaces the previous content).
	 * @throws the exceptions of the constructor.
	 */
	void open(const std::string & mode);
	/**
	 * Closes the file if it is open. A file being written is finished as by close(), and its
	 * errors are reported on stderr; it is discarded instead if a section is still open.
	 */
	~Kff_file();
	/**
	 * Closes the file. In writing mode, writes the index and the footer (if indexed), the final
	 * signature, and saves the end of the buffer on the disk. Does nothing on a closed file.
	 *
	 * @param write_buffer false to discard the file: nothing more is saved on the disk and the
	 * file is deleted when the object is destroyed. The file can still be read from memory with
	 * open("r") before that.
	 * @throws kff::UsageError a section is still open (writing mode, write_buffer true). The file
	 * stays open: close the section, then the file.
	 * @throws kff::IoError the file cannot be created or written. The object is closed.
	 */
	void close(bool write_buffer=true);

	// ----- Bytes of the file -----
	/**
	 * Reads size bytes at the current position, and moves after them.
	 *
	 * @param bytes Array of at least size bytes.
	 * @param size Number of bytes to read.
	 * @throws kff::UsageError the file is not opened for reading.
	 * @throws kff::FormatError the file ends before.
	 * @throws kff::IoError the system cannot read the file.
	 */
	void read(uint8_t * bytes, uint64_t size);
	/**
	 * Writes size bytes at the current position (the end of the file). Raw writing: the caller is
	 * responsible for the format of these bytes (to copy a whole section, register it first with
	 * register_position()).
	 *
	 * @throws kff::UsageError the file is not opened for writing.
	 * @throws kff::IoError the system cannot write the file.
	 */
	void write(const uint8_t * bytes, uint64_t size);
	/**
	 * Writes size bytes at position, before the current position, which does not change.
	 *
	 * @throws kff::UsageError the file is not opened for writing, or position is after its end.
	 * @throws kff::IoError the system cannot write the file.
	 */
	void write_at(const uint8_t * bytes, uint64_t size, uint64_t position);
	/** Current position, in bytes from the beginning of the file. */
	uint64_t tellp() const;
	/**
	 * Moves the current position by size bytes (negative to go back).
	 *
	 * @throws kff::FormatError (reading mode) or kff::UsageError (writing mode): the position is
	 * out of the file.
	 */
	void jump(int64_t size);
	/**
	 * Moves the current position to position, from the beginning of the file or from its end.
	 *
	 * @throws kff::FormatError (reading mode) or kff::UsageError (writing mode): the position is
	 * out of the file.
	 */
	void jump_to(uint64_t position, bool from_end=false);

	/**
	 * Writing mode: closes the stream of the file until the next writing on the disk, which opens
	 * it again. For programs that write many files at the same time (limit of open files). The
	 * file does not change.
	 */
	void tmp_close();
	/** Opens again a stream closed by tmp_close() (called by the writing functions). */
	void reopen();
	/** Creates the file on disk in writing mode (the first time the buffer is saved). */
	void create_file();

	// ----- Index -----
	/**
	 * Writing mode: true (default) to write an index of the sections and a footer at the end of
	 * the file. Without them, the file can only be read sequentially.
	 */
	void set_indexation(bool indexed);
	/**
	 * Writing mode: registers in the index a section of type section_type that starts at the
	 * current position. The constructors of the sections call it: call it only before copying a
	 * whole section with write().
	 */
	void register_position(char section_type);

	// ----- Header -----
	/**
	 * Writing mode: 2-bit values of A, C, G and T (the 2 low bits of each argument are used, they
	 * must be different). Can be called at any time.
	 *
	 * @throws kff::UsageError two values are equal, or the file is not opened for writing.
	 */
	void write_encoding(uint8_t a, uint8_t c, uint8_t g, uint8_t t);
	/** write_encoding() with an array of the 4 values A, C, G, T. */
	void write_encoding(const uint8_t * encoding);
	/** Writing mode: each kmer is present only once in the file. */
	void set_uniqueness(bool uniqueness);
	/** Writing mode: a kmer and its reverse complement are not both present in the file. */
	void set_canonicity(bool canonicity);
	/**
	 * Writing mode: metadata of the file (text or binary data), once, before the first section.
	 * Without metadata, an empty metadata is written.
	 *
	 * @throws kff::UsageError metadata already written, a section already written, or the file is
	 * not opened for writing.
	 */
	void write_metadata(uint32_t size, const uint8_t * data);
	/**
	 * Reading mode: reads the metadata (metadata_size bytes) in data, before the first section.
	 * Without this call, the metadata is skipped.
	 */
	void read_metadata(uint8_t * data);
	/** Skips (reading) or writes empty (writing) metadata if this was not done yet. */
	void complete_header();

	// ----- Sections -----
	/**
	 * Reading mode: type of the section at the current position ('v', 'i', 'r' or 'm'), which is
	 * not consumed. Skips the metadata before the first section. Returns 0 at the end of the file.
	 */
	char read_section_type();
	/**
	 * Reading mode: jumps over the next section if it is a section of blocks ('r' or 'm').
	 *
	 * @return true if a section was skipped, false otherwise (other type of section, end of the
	 * file, file not opened for reading).
	 * @throws kff::FormatError invalid section.
	 */
	bool jump_next_section();
};


/**
 * Base of the sections. A section is opened on a Kff_file by the constructor of its class: in
 * reading mode, at the current position of the file, where read_section_type() gives its type;
 * in writing mode, at the end of the file.
 */
class Section {
	public:
		/** File of the section, nullptr once the section is closed. */
		Kff_file * file;
		/** Position of the first byte of the section in the file. */
		int64_t beginning;

		/**
		 * @throws kff::UsageError (writing mode) another section is open in the file.
		 */
		Section(Kff_file * file);
		virtual ~Section() {};

		/**
		 * Reading mode: copies the rest of the section at the end of the file given (opened for
		 * writing, with the same variables). The index sections are not copied.
		 */
		virtual void copy(Kff_file * /*file*/) {};
		/** Closes the section (see the close() of each class). */
		void close();
};


class SectionBuilder {
public:
	/**
	 * Reading mode: opens the section at the current position of the file, of the class of its
	 * type.
	 *
	 * @return A new section, to delete by the caller.
	 * @throws kff::FormatError unknown section type, or invalid section.
	 */
	static Section * build(Kff_file * file);
};


/**
 * Section of variables ('v'): names and 64-bit values, such as k, m, max and data_size, used by
 * the sections that follow it. Each 'v' section replaces the variables of the previous one
 * (Kff_file::global_vars).
 *
 * Reading: the constructor reads all the variables (vars). Writing: write_var(), then close(),
 * which writes the section.
 */
class Section_GV : public Section {
private:
	void read_section();
	void read_var();


public:
	/** Number of variables of the section. */
	uint64_t nb_vars;
	/** Variables of the section. */
	std::map<std::string, uint64_t> vars;

	/**
	 * @throws kff::FormatError (reading mode) invalid section.
	 * @throws kff::UsageError (writing mode) another section is open in the file.
	 */
	Section_GV(Kff_file * file);
	/**
	 * Writing mode: declares a variable (a second value for the same name replaces the first).
	 *
	 * @throws kff::UsageError the name contains a null character, or the section is closed.
	 */
	void write_var(const std::string & var_name, uint64_t value);
	/** Copies the variables of the section in a new 'v' section of the file given (nothing if
	 * there is no variable). */
	void copy(Kff_file * file);
	/**
	 * Closes the section. In writing mode, writes the variables. Closing a closed section does
	 * nothing.
	 */
	void close();
};


/**
 * Reading of the blocks of a section of raw sequences ('r') or of minimizer sequences ('m').
 */
class Block_section_reader {
protected:
	uint8_t nb_kmers_bytes;

	friend class Kff_reader;

public:
	/** Number of blocks of the section (reading mode), or written so far (writing mode). */
	uint64_t nb_blocks;
	/** Reading mode: number of blocks not read yet. */
	uint64_t remaining_blocks;
	/** Variables of the section. */
	uint64_t k;
	uint64_t max;
	uint64_t data_size;

	virtual ~Block_section_reader(){};

	/**
	 * Reading mode: opens the section of blocks at the current position of the file.
	 *
	 * @return A new Section_Raw or Section_Minimizer, to delete by the caller, or nullptr if the
	 * next section is of another type.
	 * @throws kff::FormatError invalid section.
	 */
	static Block_section_reader * construct_section(Kff_file * file);
	/**
	 * Reads the next block: its sequence (n + k - 1 nucleotides, minimizer included) in seq, its
	 * data (n * data_size bytes) in data.
	 *
	 * @param seq Array of at least (k + max - 1 + 3) / 4 bytes.
	 * @param data Array of at least max * data_size bytes.
	 * @return n, the number of kmers of the block.
	 * @throws kff::FormatError invalid block. kff::UsageError the section is closed.
	 */
	virtual uint64_t read_compacted_sequence(uint8_t* /*seq*/, uint8_t* /*data*/) {return 0;}
	/**
	 * Reads the next block in one array: its sequence, then its data right after the last byte of
	 * the sequence.
	 *
	 * @param seq_data Array of at least (k + max - 1 + 3) / 4 + max * data_size bytes.
	 * @return n, the number of kmers of the block.
	 * @throws kff::FormatError invalid block. kff::UsageError the section is closed.
	 */
	virtual uint64_t read_compacted_sequence(uint8_t* /*seq_data*/) {return 0;}
	/** Skips the next block. @throws kff::FormatError invalid block. */
	virtual void jump_sequence() {}
	/** Skips the blocks not read yet. @throws kff::FormatError invalid block. */
	void jump_section() {
		while (this->remaining_blocks > 0)
			this->jump_sequence();
	}
};


/**
 * Index section ('i'): positions of the sections of the file and their types. The positions are
 * relative to the end of the index section. next_index is the position of the next index
 * section, relative to the end of this one (0: none).
 *
 * The index of a file written by Kff_file is written by close(): this class is useful to read
 * it (Kff_file::index) or to write an index by hand.
 */
class Section_Index : public Section {
private:

	friend class Kff_file;
	using Section::copy;

public:
	/** Relative position of each section -> its type. */
	std::map<int64_t, char> index;
	int64_t next_index;

	/**
	 * @throws kff::FormatError (reading mode) invalid section.
	 * @throws kff::UsageError (writing mode) another section is open in the file.
	 */
	Section_Index(Kff_file * file);
	~Section_Index(){};
	/** Writing mode: adds a section of type section_type at the relative position index. */
	void register_section(char section_type, int64_t index);
	void set_next_index(int64_t index);
	/** Closes the section. In writing mode, writes it. */
	void close();
};


/**
 * Section of raw sequences ('r'): blocks of kmers given by their sequence. Needs the variables
 * k, max and data_size.
 *
 * Writing: write_compacted_sequence() for each block, then close(), which writes the number of
 * blocks. Reading: nb_blocks blocks to read with read_compacted_sequence() or to skip with
 * jump_sequence().
 */
class Section_Raw: public Section, public Block_section_reader {
private:
	friend class Kff_file;
	friend class Block_section_reader;

	uint32_t read_section_header();

public:
	/**
	 * @throws kff::FormatError (reading mode) invalid section, or k, max, data_size missing or
	 * invalid (k = 0, max = 0, values above 2^60).
	 * @throws kff::UsageError (writing mode) the same variables not declared or invalid, or another
	 * section is open.
	 */
	Section_Raw(Kff_file * file);
	~Section_Raw(){};

	/** See Block_section_reader::read_compacted_sequence(uint8_t*, uint8_t*). */
	uint64_t read_compacted_sequence(uint8_t* seq, uint8_t* data);
	/** See Block_section_reader::read_compacted_sequence(uint8_t*). */
	uint64_t read_compacted_sequence(uint8_t* seq_data);
	/**
	 * Writing mode: writes a block of seq_size - k + 1 kmers.
	 *
	 * @param seq Sequence of seq_size nucleotides ((seq_size + 3) / 4 bytes, right aligned).
	 * @param seq_size Number of nucleotides, from k to k + max - 1.
	 * @param data_array Data of the kmers: (seq_size - k + 1) * data_size bytes.
	 * @throws kff::UsageError seq_size out of these bounds (when max is a power of 256, max kmers
	 * do not fit in their field: at most max - 1), or the section is closed.
	 * @throws kff::IoError the system cannot write the file.
	 */
	void write_compacted_sequence(const uint8_t * seq, uint64_t seq_size, const uint8_t * data_array);
	/** Skips the next block. */
	void jump_sequence();
	/** Copies the blocks not read yet in a new raw section of the file given. */
	void copy(Kff_file * file);
	/**
	 * Closes the section. In writing mode, writes the number of blocks. In reading mode, skips the
	 * blocks not read (the file is then at the next section). Closing a closed section does
	 * nothing.
	 */
	void close();
};


/**
 * Section of minimizer sequences ('m'): blocks of kmers that share a minimizer of m nucleotides,
 * stored once for the section. Each block stores its sequence without the minimizer and the
 * position of the minimizer in it. Needs the variables k, m, max and data_size.
 *
 * Writing: write_minimizer(), then the blocks (write_compacted_sequence() with the full sequence,
 * or write_compacted_sequence_without_mini()), then close(). Reading: the minimizer is in
 * minimizer; the blocks are read with their minimizer (read_compacted_sequence()) or without
 * (read_compacted_sequence_without_mini()).
 */
class Section_Minimizer : public Section, public Block_section_reader {
private:
	Section_Minimizer(const Section_Minimizer &) = delete;
	Section_Minimizer() = delete;

	friend class Kff_file;
	friend class Block_section_reader;

	uint64_t nb_bytes_mini;
	uint8_t mini_pos_bytes;
	// Working space to insert/remove the minimizer (reused between blocks)
	std::vector<uint8_t> nucleotide_buffer;

	uint32_t read_section_header();
	// Bodies of the two read_compacted_sequence_without_mini(), inlined in the functions that
	// read the blocks with their minimizer
	inline uint64_t read_without_mini(uint8_t* seq, uint8_t* data, uint64_t & mini_pos);
	inline uint64_t read_without_mini(uint8_t* seq_data, uint64_t & mini_pos);

public:
	/** Size of the minimizer, in nucleotides. */
	uint64_t m;
	/**
	 * @throws kff::FormatError (reading mode) invalid section, k, m, max, data_size missing or
	 * invalid (k = 0, max = 0, m > k, values above 2^60), or minimizer longer than the file.
	 * @throws kff::UsageError (writing mode) the same variables not declared or invalid, or another
	 * section is open.
	 */
	Section_Minimizer(Kff_file * file);
	/** Takes the place of sm (the file, the minimizer and the position in the section). */
	Section_Minimizer& operator= ( Section_Minimizer && sm);
	~Section_Minimizer();
	/** Minimizer of the section: m nucleotides, (m + 3) / 4 bytes, right aligned. Owned by the
	 * section. */
	uint8_t * minimizer;

	/**
	 * Writing mode: the minimizer of the section, (m + 3) / 4 bytes, right aligned. Can be called
	 * at any time before close().
	 */
	void write_minimizer(const uint8_t * minimizer);
	/**
	 * Writing mode: writes a block from its sequence without the minimizer.
	 *
	 * @param seq Sequence without the minimizer: seq_size nucleotides.
	 * @param seq_size Number of nucleotides without the minimizer: the block has seq_size + m
	 * nucleotides, from k to k + max - 1.
	 * @param mini_pos Position of the minimizer in the full sequence: from 0 to seq_size.
	 * @param data_array Data of the kmers: (seq_size + m - k + 1) * data_size bytes.
	 * @throws kff::UsageError a value out of these bounds, or the section is closed.
	 * @throws kff::IoError the system cannot write the file.
	 */
	void write_compacted_sequence_without_mini(const uint8_t * seq, uint64_t seq_size, uint64_t mini_pos, const uint8_t * data_array);
	/**
	 * Writing mode: writes a block from its full sequence, minimizer included (the library removes
	 * the minimizer).
	 *
	 * @param seq Full sequence: seq_size nucleotides, minimizer included.
	 * @param seq_size Number of nucleotides of the block, from k to k + max - 1.
	 * @param mini_pos Position of the first nucleotide of the minimizer: from 0 to seq_size - m.
	 * @param data_array Data of the kmers: (seq_size - k + 1) * data_size bytes.
	 * @throws kff::UsageError a value out of these bounds, or the section is closed.
	 * @throws kff::IoError the system cannot write the file.
	 */
	void write_compacted_sequence(const uint8_t * seq, uint64_t seq_size, uint64_t mini_pos, const uint8_t * data_array);
	/**
	 * Inserts the minimizer of the section in a sequence read without it.
	 *
	 * @param nb_kmer Number of kmers of the block.
	 * @param seq Sequence without the minimizer, replaced by the full sequence: the array must
	 * hold (nb_kmer + k - 1 + 3) / 4 bytes.
	 * @param mini_pos Position of the minimizer in the full sequence.
	 */
	void add_minimizer(uint64_t nb_kmer, uint8_t * seq, uint64_t mini_pos);
	/**
	 * Reads the next block without inserting its minimizer.
	 *
	 * @param seq Array of at least (k + max - 1 - m + 3) / 4 bytes: sequence of n + k - 1 - m
	 * nucleotides.
	 * @param data Array of at least max * data_size bytes.
	 * @param mini_pos Position of the minimizer in the full sequence.
	 * @return n, the number of kmers of the block.
	 * @throws kff::FormatError invalid block. kff::UsageError the section is closed.
	 */
	uint64_t read_compacted_sequence_without_mini(uint8_t* seq, uint8_t* data, uint64_t & mini_pos);
	/**
	 * Reads the next block without inserting its minimizer, in one array: the sequence, then the
	 * data right after its last byte.
	 *
	 * @param seq_data Array of at least (k + max - 1 - m + 3) / 4 + max * data_size bytes.
	 * @param mini_pos Position of the minimizer in the full sequence.
	 * @return n, the number of kmers of the block.
	 * @throws kff::FormatError invalid block. kff::UsageError the section is closed.
	 */
	uint64_t read_compacted_sequence_without_mini(uint8_t* seq_data, uint64_t & mini_pos);
	/** See Block_section_reader::read_compacted_sequence(uint8_t*, uint8_t*): the sequence
	 * includes the minimizer. */
	uint64_t read_compacted_sequence(uint8_t* seq, uint8_t* data);
	/** See Block_section_reader::read_compacted_sequence(uint8_t*): the sequence includes the
	 * minimizer. */
	uint64_t read_compacted_sequence(uint8_t* seq_data);
	/** Skips the next block. */
	void jump_sequence();
	/** Copies the minimizer and the blocks not read yet in a new minimizer section of the file
	 * given. */
	void copy(Kff_file * file);
	/**
	 * Closes the section. In writing mode, writes the number of blocks. In reading mode, skips the
	 * blocks not read. Closing a closed section does nothing.
	 */
	void close();
};


/**
 * High level reading: enumerates the kmers of a file and their data, through all its sections,
 * with next_kmer() (one kmer at a time) or next_block() (one block at a time). After an exception
 * of has_next(), next_kmer() or next_block() (invalid file), the reader cannot be used anymore:
 * these functions then throw kff::UsageError.
 *
 * @code
 * Kff_reader reader("file.kff");
 * uint8_t * kmer;
 * uint8_t * data;
 * while (reader.next_kmer(kmer, data)) {
 *     // kmer: reader.k nucleotides, (reader.k + 3) / 4 bytes; data: reader.data_size bytes
 * }
 * @endcode
 *
 * k, max and data_size are the variables of the section being read: they can change from a
 * section to the next, and are up to date after has_next() returned true. The reader can be moved,
 * not copied.
 */
class Kff_reader {
private:
	// Copy of the kmer returned by next_kmer()
	std::vector<uint8_t> kmer_buffer;
	// Block being enumerated: its sequence (right aligned, as in the file), then its data
	std::vector<uint8_t> block_buffer;
	// Sequence of the block shifted to the right by 1, 2 and 3 nucleotides. Every kmer ends on a
	// byte boundary in the sequence or in one of its shifts, from where it is copied.
	std::vector<uint8_t> shift_buffers[3];
	// Size in nucleotides of current sequence
	uint64_t current_seq_nucleotides;
	// Size in bytes of current sequence
	uint64_t current_seq_bytes;
	// Number of kmers in the current sequence
	uint64_t current_seq_kmers;
	// Number of kmer remaining in the current block
	uint64_t remaining_kmers;
	// Section being read, nullptr between sections
	std::unique_ptr<Block_section_reader> current_section;
	// Remaining blocks before end of the section
	uint64_t remaining_blocks;
	// An exception left the reader at an unknown position in the file: it cannot be used anymore
	bool failed;


	void read_until_first_section_block();
	void read_next_block();
	void read_variables();
	void size_buffers();
	void end_of_block();
	inline void check_usable() const;
	void swap(Kff_reader & other) noexcept;

public:
	/** Variables k, data_size and max of the last 'v' section that declared them: those of the
	 * next kmer after has_next(). A 'v' section that declares max without data_size is read with
	 * data_size = 0 (the specification requires data_size; version 1.1 read these files so). */
	uint64_t k;
	uint64_t data_size;
	uint64_t max;

	/** The file read, owned by the reader (nullptr in a reader moved to another one). */
	Kff_file * file;

	/**
	 * Opens the file and reads until its first block.
	 *
	 * @throws kff::IoError the file cannot be opened.
	 * @throws kff::FormatError the file is not a valid KFF file.
	 */
	Kff_reader(const std::string & filename);
	~Kff_reader();
	// A reader owns its file: it can be moved, not copied
	Kff_reader(const Kff_reader &) = delete;
	Kff_reader & operator=(const Kff_reader &) = delete;
	Kff_reader(Kff_reader && other) noexcept;
	Kff_reader & operator=(Kff_reader && other) noexcept;

	/**
	 * True if a kmer remains. Reads the next sections of variables and index if needed: k, max and
	 * data_size are then those of the next kmer.
	 *
	 * @throws kff::FormatError invalid file.
	 */
	bool has_next();
	/**
	 * Copies the next block in the arrays of the caller: its sequence (n + k - 1 nucleotides,
	 * right aligned) and its data (n * data_size bytes). After calls to next_kmer(), returns the
	 * kmers of the current block not returned yet.
	 *
	 * @param sequence Array of at least (k + max - 1 + 3) / 4 bytes, for the k and max of the
	 * section (call has_next() first: they change between sections). Set to nullptr at the end.
	 * @param data Array of at least max * data_size bytes. Set to nullptr at the end.
	 * @return n, the number of kmers of the block, 0 at the end of the file.
	 * @throws kff::FormatError invalid file.
	 * @throws kff::UsageError sequence is nullptr, or data is nullptr while data_size > 0.
	 */
	uint64_t next_block(uint8_t* & sequence, uint8_t* & data);
	/**
	 * Next kmer and its data.
	 *
	 * @param sequence Set to the kmer: k nucleotides, (k + 3) / 4 bytes, right aligned.
	 * @param data Set to its data: data_size bytes.
	 * The two arrays belong to the reader and are valid until the next call to the reader.
	 * @return false at the end of the file (the pointers are then set to nullptr).
	 * @throws kff::FormatError invalid file.
	 */
	bool next_kmer(uint8_t* & sequence, uint8_t* & data);

	/**
	 * Value of a variable of the current scope (last 'v' section read).
	 *
	 * @throws kff::UsageError the variable is not defined (see has_var()).
	 */
	uint64_t get_var(const std::string & name) const;
	/** True if the variable is defined in the current scope. */
	bool has_var(const std::string & name) const;
	/** 2-bit values of A, C, G and T in the file (4 values). */
	uint8_t * get_encoding();
};

#endif
