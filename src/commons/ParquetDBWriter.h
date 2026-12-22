#ifndef PARQUETWRITER_H
#define PARQUETWRITER_H
#include "MemoryTracker.h"
#include "Parameters.h"
#include "TranslateNucl.h"
#include "Orf.h"
#include "DBReader.h"
#include "mmparquet.h"
#include <functional>

class ParquetDBWriter : public MemoryTracker{
public:
    // optional columns of a line based DB, detected from its data (detectLineLayout)
    enum LayoutOptional {
        OPT_NONE         = 0,
        OPT_ORF          = 1,   // alignment: qOrfStart, qOrfEnd, tOrfStart, tOrfEnd
        OPT_BACKTRACE    = 2,   // alignment: backtrace
        OPT_TAX          = 4,   // alignment: taxid, rank, name appended by addtaxonomy
        OPT_TAX_RANKS    = 8,   // taxonomy (or OPT_TAX): ranks
        OPT_TAX_LINEAGE  = 16,  // taxonomy (or OPT_TAX): lineage
        OPT_TAX_AGGREGATE = 32  // taxonomy: num_seqs, assigned_seqs, agree_seqs, support (aggregatetax)
    };
    struct LineLayout {
        unsigned int optional;
        size_t extraColumns;
        LineLayout() : optional(OPT_NONE), extraColumns(0) {}
    };

    // createtsv and convertalis use SORT_MODE_AUTO: keyorder if the DB fits into half of the
    // available memory, else spillsort; SORT_MODE_LINEAR is only reachable from code
    enum SortMode {
        SORT_MODE_AUTO = 0,
        SORT_MODE_LINEAR = 1,
        SORT_MODE_KEYORDER = 2,
        SORT_MODE_SPILLSORT = 3
    };

    enum ColumnType { COL_INT8, COL_UINT8, COL_INT16, COL_INT32, COL_INT64, COL_FLOAT, COL_DOUBLE, COL_STRING, COL_UINT32 };
    struct ColumnSpec {
        std::string name;
        ColumnType type;
    };
    static const char* columnTypeName(const ColumnType type);
    static bool isLineBased(const int dbtype);
    static std::vector<ColumnSpec> dbTypeColumns(const int dbtype, const LineLayout& layout);
    static LineLayout detectLineLayout(DBReader<DBKeyType>& reader, const int thread_idx = 0);

    struct WriterOptions {
        int compression = mmparquet::COMPRESSION_ZSTD;
        int compressionLevel = 3;
        size_t rowGroupSize = 128 * 1024 * 1024;
    };
    static WriterOptions writerOptionsFromParameters(const Parameters& par);
    static void validateParameters(const Parameters& par);
    void setWriterOptions(const WriterOptions& options);

    struct ConvertHooks {
        std::function<std::vector<std::string>(size_t files)> partNames;
        std::function<void(ParquetDBWriter& writer, const std::string& file)> openPart;
        std::function<void(ParquetDBWriter& writer, DBKeyType key, char* data, size_t len, unsigned int thread_idx)> writeEntry;
        size_t minFiles;
        ConvertHooks() : minFiles(0) {}
    };
    static void writeDbAsParquet(DBReader<DBKeyType>& reader, const int sortMode, const int threads,
                                 const WriterOptions& options, const ConvertHooks& hooks);
    static std::vector<std::string> directoryPartNames(const std::string& dir, const size_t files);
    static constexpr const char* DBTYPE_METADATA_KEY = "mmseqs.dbtype";

    void init(const char* resultFile, const std::vector<int>& outcodes);
    void init(const char* resultFile, const std::vector<ColumnSpec>& specs);
    void setDbtype(const int dbtype) { this->dbtype = dbtype & ~(1 << 31); }
    ~ParquetDBWriter();
    void writeCell(const char* s, const size_t n, const int record_num);
    void writeCell(const std::string& record_value, const int record_num);
    void writeCell(const double& record_value, const int record_num);
    void writeCell(const int& record_value, const int record_num);
    void writeCell(const int64_t& record_value, const int record_num);
    void writeCell(const float& record_value, const int record_num);
    void writeField(const int column, const char* s, const size_t n);
    void writeFields(const char* start, const char* end, const int firstColumn, const DBKeyType key);
    void writeEntry(const std::string& entryName, const char* data, const size_t len);
    void addSeqBasedOnAln(const int record_num, const char *seq, unsigned int offset,
                        const std::string &bt, bool reverse, bool isReverseStrand,
                        bool translateSequence, const TranslateNucl &translateNucl);
    void endRow();
    size_t getRowsWritten() const { return rowsWritten; }
    // values go straight into the pages of the parquet writer, there is nothing to flush
    void flush() {}
    void close();
private:
    mmparquet::Writer writer;
    int dbtype = -1;
    size_t rowsWritten = 0;
    WriterOptions writerOptions;
    std::vector<std::string> columnNames;
    std::vector<ColumnType> columnTypes;
    DBKeyType currentKey = 0;

    static unsigned int detectTaxonomyColumns(const char* entry, size_t& extraColumns);
    static ColumnSpec outcodeSpec(const int outcode);
    void checkWriter(const char* message);
};

#endif
