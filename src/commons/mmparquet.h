// mmparquet - a small Apache Parquet writer and reader for MMseqs2 databases.
//
// Scope (everything MMseqs2 writes, nothing more):
//   - flat schemas of REQUIRED columns
//   - types: INT8, UINT8, INT16, UINT32, INT32, INT64, FLOAT, DOUBLE, STRING
//     (INT8/UINT8/INT16/UINT32 are INT32 columns with an integer annotation, STRING is a BYTE_ARRAY)
//   - encodings: PLAIN, DELTA_BINARY_PACKED (integers), DELTA_LENGTH_BYTE_ARRAY (strings)
//   - compression: uncompressed, snappy, zstd, gzip (with zlib)
//   - statistics (min, max, null count, row counts), page index (column and offset index),
//     page CRC32 checksums, split block bloom filters, key/value metadata
//
// A Writer is single threaded and owns one file. To write from several threads, use one
// Writer (one file) per thread, there is no shared state between writers.
//
// The Reader reads what the Writer produces: files of other parquet writers can be read if they
// stay within the scope above (REQUIRED columns, v1 data pages, no dictionary encoding).
#ifndef MMPARQUET_H
#define MMPARQUET_H

#include <cstddef>
#include <cstdint>
#include <cstring>
#include <string>
#include <utility>
#include <vector>

namespace mmparquet {

enum Type {
    TYPE_INT8 = 0,
    TYPE_UINT8,
    TYPE_INT16,
    TYPE_INT32,
    TYPE_INT64,
    TYPE_FLOAT,
    TYPE_DOUBLE,
    TYPE_STRING,
    TYPE_UINT32  // INT32 with the unsigned annotation; statistics are not written for this type
};

enum Compression {
    COMPRESSION_NONE = 0,
    COMPRESSION_SNAPPY = 1,
    COMPRESSION_ZSTD = 2,
    COMPRESSION_GZIP = 3   // needs zlib (HAVE_ZLIB), otherwise writing fails with an error
};

enum Encoding {
    ENCODING_PLAIN = 0,
    // DELTA_BINARY_PACKED for integer columns, DELTA_LENGTH_BYTE_ARRAY for strings,
    // falls back to PLAIN for FLOAT and DOUBLE
    ENCODING_DELTA = 1
};

const char* typeName(Type type);

struct ColumnSpec {
    std::string name;
    Type type;
    Encoding encoding;
    bool statistics;   // min/max in the column chunk metadata and the column index
    bool bloomFilter;  // split block bloom filter per row group
    ColumnSpec() : type(TYPE_INT32), encoding(ENCODING_PLAIN), statistics(true), bloomFilter(false) {}
    ColumnSpec(const std::string& name, Type type, Encoding encoding = ENCODING_PLAIN,
               bool statistics = true, bool bloomFilter = false)
        : name(name), type(type), encoding(encoding), statistics(statistics), bloomFilter(bloomFilter) {}
};

struct WriterOptions {
    Compression compression;
    int compressionLevel;       // zstd level (gzip: 1-9), ignored by the other codecs
    size_t rowGroupSize;        // uncompressed bytes per row group
    size_t pageSize;            // uncompressed bytes per data page
    size_t maxRowsPerPage;      // 0: no limit
    bool pageChecksum;          // CRC32 per page
    bool pageIndex;             // column index and offset index
    size_t maxStatisticsSize;   // longer string min/max values are truncated
    size_t bloomFilterMaxBytes; // upper bound per column chunk, the filter shrinks to fit the data
    double bloomFilterBitsPerValue;
    // Write finished row groups on a background thread while the next one is encoded. Faster for a
    // single writer, but up to two row groups are held in memory instead of one.
    bool asyncWrite;
    // Write the pages of the largest column of a row group to the file as soon as they are
    // encoded instead of buffering them until the row group is complete (less memory, the write
    // overlaps with the encoding). The column chunks of a row group are then not stored in schema
    // order, which the format allows (the footer holds the offset of every chunk).
    // Not used together with asyncWrite.
    bool streamLargestColumn;
    std::string createdBy;
    WriterOptions()
        : compression(COMPRESSION_ZSTD), compressionLevel(3), rowGroupSize(128 * 1024 * 1024),
          pageSize(1024 * 1024), maxRowsPerPage(20000), pageChecksum(true), pageIndex(true),
          maxStatisticsSize(64), bloomFilterMaxBytes(1024 * 1024), bloomFilterBitsPerValue(12.0),
          asyncWrite(false), streamLargestColumn(true), createdBy("mmparquet version 1.0.0") {}
};

namespace detail {
struct PageInfo {
    uint64_t offset;     // relative to the column chunk start
    uint32_t size;       // header + compressed data
    uint64_t firstRow;
    uint32_t minPos, minLen, maxPos, maxLen; // into Column::pageStats
};

struct Segment {
    uint8_t* data;
    size_t size;
    size_t capacity;
};

// a piece of a column chunk, in file order
struct Run {
    const uint8_t* data;
    size_t size;
};

struct Column {
    // Values of the current page, PLAIN encoded (strings: 4 byte length + bytes).
    // direct columns (uncompressed + PLAIN): buf points into the last segment, behind room for the
    // page header, the page is written to the file from there without another copy.
    uint8_t* buf;
    size_t pos;
    size_t cap;        // fixed width: bytes of a full page, strings: usable size of buf
    uint32_t nvals;    // strings only: values in the current page
    uint32_t maxVals;  // strings only: row limit of a page
    uint32_t width;    // bytes per value, 0 for strings
    bool direct;
    uint8_t* own;      // page buffer of non direct columns
    Type type;
    int physical;      // parquet physical type
    Encoding encoding; // effective encoding
    bool statistics;
    bool bloom;
    std::string name;

    // column chunk state of the current row group
    std::vector<Segment> segments;
    std::vector<Run> runs;
    uint64_t chunkBytes;         // compressed bytes incl. page headers
    uint64_t chunkUncompressed;  // uncompressed bytes incl. page headers
    uint64_t chunkValues;        // values in flushed pages
    std::vector<PageInfo> pages;
    std::string pageStats;
    bool hasMinMax;
    uint64_t minBits, maxBits;   // fixed width chunk min/max (raw value bits)
    std::string minStr, maxStr;  // string chunk min/max
    // bloom filter
    uint32_t* bloomBits;
    size_t bloomBytes;
    bool bloomHasLast;
    uint64_t bloomLast;
    Column()
        : buf(NULL), pos(0), cap(0), nvals(0), maxVals(0), width(0), direct(false), own(NULL), type(TYPE_INT32),
          physical(0), encoding(ENCODING_PLAIN), statistics(true), bloom(false), chunkBytes(0),
          chunkUncompressed(0), chunkValues(0), hasMinMax(false), minBits(0), maxBits(0), bloomBits(NULL),
          bloomBytes(0), bloomHasLast(false), bloomLast(0) {}
};
struct AsyncIo;
} // namespace detail

class Writer {
public:
    Writer();
    ~Writer();

    // returns false on failure, see error()
    bool open(const std::string& path, const std::vector<ColumnSpec>& columns,
              const WriterOptions& options = WriterOptions());

    // Row wise interface: add one value per column for every row. The columns of a row can be
    // filled in any order, but column 0 has to be the first column that receives a value of a
    // new row (row groups are cut when column 0 starts a row).
    // addInt32 is used for INT8, UINT8, INT16 and INT32 columns.
    inline void addInt32(size_t column, int32_t value) { addFixed(column, &value, 4); }
    inline void addInt64(size_t column, int64_t value) { addFixed(column, &value, 8); }
    inline void addFloat(size_t column, float value) { addFixed(column, &value, 4); }
    inline void addDouble(size_t column, double value) { addFixed(column, &value, 8); }
    inline void addString(size_t column, const char* s, size_t len) {
        char* dst = beginString(column, len);
        // short values (names, identifiers): two fixed size copies that overlap, no call to memcpy
        if (len - 8 <= 8) {
            memcpy(dst, s, 8);
            memcpy(dst + len - 8, s + len - 8, 8);
        } else if (len - 16 <= 16) {
            memcpy(dst, s, 16);
            memcpy(dst + len - 16, s + len - 16, 16);
        } else {
            memcpy(dst, s, len);
        }
        endString(column, len);
    }
    inline void addString(size_t column, const std::string& s) { addString(column, s.data(), s.size()); }
    // Build a string value in place: write up to maxLen bytes to the returned pointer,
    // then call endString with the final length.
    inline char* beginString(size_t column, size_t maxLen) {
        detail::Column& col = cols_[column];
        if (column == 0 && rowGroupFull_) {
            cutRowGroup();
        }
        if (col.pos + 4 + maxLen > col.cap) {
            makeStringRoom(col, maxLen);
        }
        return reinterpret_cast<char*>(col.buf + col.pos + 4);
    }
    inline void endString(size_t column, size_t len) {
        detail::Column& col = cols_[column];
        const uint32_t l = static_cast<uint32_t>(len);
        memcpy(col.buf + col.pos, &l, 4);
        col.pos += 4 + len;
        if (++col.nvals >= col.maxVals) {
            flushPage(col);
        }
    }

    // Batch interface: write n values to a column. Every column has to receive the same number
    // of rows, column 0 first.
    void writeInt32(size_t column, const int32_t* values, size_t n) { writeFixed(column, values, n, 4); }
    void writeInt64(size_t column, const int64_t* values, size_t n) { writeFixed(column, values, n, 8); }
    void writeFloat(size_t column, const float* values, size_t n) { writeFixed(column, values, n, 4); }
    void writeDouble(size_t column, const double* values, size_t n) { writeFixed(column, values, n, 8); }
    // value i is data[offsets[i]] .. data[offsets[i + 1]], offsets has n + 1 entries
    void writeStrings(size_t column, const char* data, const uint64_t* offsets, size_t n);

    // key/value metadata of the file footer
    void setMetadata(const std::string& key, const std::string& value);

    // ends the current row group, all columns must hold the same number of rows
    bool flushRowGroup();
    // writes the remaining rows and the footer and closes the file
    bool close();

    bool isOpen() const { return fd_ >= 0; }
    bool ok() const { return error_.empty(); }
    const std::string& error() const { return error_; }
    // rows in finished row groups plus complete rows of the current one (by column 0)
    uint64_t rowsWritten() const;
    // bytes written to the file so far
    uint64_t bytesWritten() const { return filePos_; }
    size_t numColumns() const { return cols_.size(); }

private:
    Writer(const Writer&);
    Writer& operator=(const Writer&);

    inline void addFixed(size_t column, const void* value, size_t width) {
        detail::Column& col = cols_[column];
        if (column == 0 && rowGroupFull_) {
            cutRowGroup();
        }
        memcpy(col.buf + col.pos, value, width);
        col.pos += width;
        if (col.pos >= col.cap) {
            flushPage(col);
        }
    }
    void writeFixed(size_t column, const void* values, size_t n, size_t width);
    void makeStringRoom(detail::Column& col, size_t len);
    void flushPage(detail::Column& col);
    void emitPage(detail::Column& col, const uint8_t* values, size_t bytes, size_t n);
    void beginDirectPage(detail::Column& col, size_t minBody);
    void cutRowGroup();
    bool writeRowGroup(bool final);
    void appendToChunk(detail::Column& col, const uint8_t* data, size_t len);
    detail::Segment takeSegment(size_t minCapacity);
    void recycleSegments(std::vector<detail::Segment>& segments);
    bool writeAll(const void* data, size_t len);
    bool writeRuns(const std::vector<detail::Run>& runs, uint64_t offset);
    void flushStream(detail::Column& col);
    bool waitForIo();
    void ioLoop();
    void fail(const std::string& message);
    void releaseColumns();

    std::vector<detail::Column> cols_;
    WriterOptions options_;
    int fd_;
    uint64_t filePos_;
    bool rowGroupFull_;
    uint64_t rowGroupBytes_;
    uint64_t totalRows_;
    uint64_t numRowGroups_;
    std::string rowGroupMeta_; // thrift encoded RowGroup structs
    std::vector<std::pair<std::string, std::string> > metadata_;
    std::string error_;
    std::vector<uint8_t> encodeBuf_;
    std::vector<uint8_t> compressBuf_;
    int streamCol_;          // column whose pages go straight to the file, -1: none
    uint64_t streamPos_;     // file position of its next bytes
    size_t streamPending_;   // bytes of it that are not written yet
    std::vector<detail::Segment> pool_; // unused segments
    size_t segmentSize_;
    detail::AsyncIo* io_;
    void* zstd_;
};

struct ColumnInfo {
    std::string name;
    Type type;
};

// Values of one column. Strings are stored as offsets (size + 1 entries) into bytes.
struct ColumnData {
    Type type;
    size_t size;
    std::vector<int32_t> i32; // INT8, UINT8, INT16, INT32
    std::vector<int64_t> i64;
    std::vector<float> f32;
    std::vector<double> f64;
    std::vector<uint64_t> offsets;
    std::vector<char> bytes;
    ColumnData() : type(TYPE_INT32), size(0) {}
    void clear();
    const char* str(size_t i) const { return bytes.data() + offsets[i]; }
    size_t strLen(size_t i) const { return static_cast<size_t>(offsets[i + 1] - offsets[i]); }
};

struct Statistics {
    bool hasMinMax;
    bool minExact, maxExact;
    bool hasNullCount;
    int64_t nullCount;
    std::string min, max; // PLAIN encoded values (strings: the bytes)
    Statistics() : hasMinMax(false), minExact(true), maxExact(true), hasNullCount(false), nullCount(0) {}
    template <typename T> T minAs() const { T v; memcpy(&v, min.data(), sizeof(T)); return v; }
    template <typename T> T maxAs() const { T v; memcpy(&v, max.data(), sizeof(T)); return v; }
};

struct PageIndexEntry {
    uint64_t offset;
    uint32_t compressedSize;
    uint64_t firstRow;
    std::string min, max; // empty if the column has no column index
};

class Reader {
public:
    Reader();
    ~Reader();

    bool open(const std::string& path);
    void close();
    bool ok() const { return error_.empty(); }
    const std::string& error() const { return error_; }

    uint64_t numRows() const { return numRows_; }
    size_t numColumns() const { return columns_.size(); }
    const ColumnInfo& column(size_t i) const { return columns_[i]; }
    int columnIndex(const std::string& name) const;
    size_t numRowGroups() const { return rowGroups_.size(); }
    uint64_t rowGroupRows(size_t rowGroup) const { return rowGroups_[rowGroup].numRows; }
    const std::string& createdBy() const { return createdBy_; }
    bool getMetadata(const std::string& key, std::string& value) const;
    const std::vector<std::pair<std::string, std::string> >& metadata() const { return metadata_; }

    // Decodes one column chunk. With append, the values are added to the existing content of out.
    // Thread safe: several threads may read different column chunks of one Reader concurrently.
    bool readColumn(size_t rowGroup, size_t column, ColumnData& out, bool append = false) const;
    // Decodes a column of all row groups.
    bool readColumn(size_t column, ColumnData& out) const;

    bool statistics(size_t rowGroup, size_t column, Statistics& out) const;
    uint64_t compressedSize(size_t rowGroup, size_t column) const;
    uint64_t uncompressedSize(size_t rowGroup, size_t column) const;
    Compression compression(size_t rowGroup, size_t column) const;
    // 1: value may be present, 0: value is not in the column chunk, -1: no bloom filter (or error)
    int bloomFilterContains(size_t rowGroup, size_t column, const void* value, size_t len) const;
    int bloomFilterContains(size_t rowGroup, size_t column, int32_t value) const { return bloomFilterContains(rowGroup, column, &value, 4); }
    int bloomFilterContains(size_t rowGroup, size_t column, int64_t value) const { return bloomFilterContains(rowGroup, column, &value, 8); }
    int bloomFilterContains(size_t rowGroup, size_t column, const std::string& value) const { return bloomFilterContains(rowGroup, column, value.data(), value.size()); }
    // size of the bloom filter bitset in bytes, 0 if there is none
    size_t bloomFilterBytes(size_t rowGroup, size_t column) const;
    // page locations and, if present, page min/max values
    bool pageIndex(size_t rowGroup, size_t column, std::vector<PageIndexEntry>& out) const;

    // verify page checksums while reading (default: on)
    void setVerifyChecksums(bool verify) { verifyCrc_ = verify; }

private:
    Reader(const Reader&);
    Reader& operator=(const Reader&);

    struct Chunk {
        int physical;
        int codec;
        uint64_t numValues;
        uint64_t start;            // first page (dictionary or data)
        uint64_t compressedSize;
        uint64_t uncompressedSize;
        int64_t bloomOffset, bloomLength;
        int64_t columnIndexOffset, columnIndexLength;
        int64_t offsetIndexOffset, offsetIndexLength;
        Statistics stats;
    };
    struct RowGroup {
        uint64_t numRows;
        std::vector<Chunk> chunks;
    };
    struct SchemaColumn {
        int physical;
    };

    bool readAt(uint64_t offset, void* dst, size_t len) const;
    bool setError(const std::string& message) const;

    int fd_;
    uint64_t fileSize_;
    uint64_t numRows_;
    bool verifyCrc_;
    std::vector<ColumnInfo> columns_;
    std::vector<SchemaColumn> schema_;
    std::vector<RowGroup> rowGroups_;
    std::vector<std::pair<std::string, std::string> > metadata_;
    std::string createdBy_;
    mutable std::string error_;
};

// codec helpers, exposed for tests
size_t snappyMaxCompressedLength(size_t n);
size_t snappyCompress(const uint8_t* in, size_t n, uint8_t* out);
// returns false on corrupt input, outLen must be the exact uncompressed length
bool snappyUncompress(const uint8_t* in, size_t n, uint8_t* out, size_t outLen);
bool snappyUncompressedLength(const uint8_t* in, size_t n, size_t& len);
uint32_t crc32(const uint8_t* data, size_t len, uint32_t crc = 0);
uint64_t xxhash64(const void* data, size_t len, uint64_t seed = 0);
// the SIMD kernels in use ("avx512", "avx2", "sse4.2", "neon" or "scalar") and their comparison
// with the portable implementation
const char* simdName();
bool simdSelfTest();

} // namespace mmparquet

#endif
