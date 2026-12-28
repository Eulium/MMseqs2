#ifndef HEADER_LOOKUP_H
#define HEADER_LOOKUP_H

// Helpers of the output modules (createtsv, convertalis) for the two lookups they do for every
// row: the entry of a key in a (header) database, and the identifier inside a FASTA header.

#include "DBReader.h"
#include "Util.h"

#include <cstring>

#ifdef OPENMP
#include <omp.h>
#endif

// Entry of a key in a database. The keys of nearly all databases are 0..N-1 in id order, so the
// id of a key is the key itself. This is checked once for the whole index; getId() then needs no
// search (DBReader::getId is a binary search, about log2(N) cache misses for a large database).
// Databases with other keys use DBReader::getId as before, the result is the same in both cases.
class KeyLookup {
public:
    KeyLookup() : reader(NULL), size(0), identity(false) {}

    void init(DBReader<DBKeyType> *dbr, int threads) {
        reader = dbr;
        size = dbr->getSize();
        bool same = true;
#pragma omp parallel for schedule(static) num_threads(threads) reduction(&&:same)
        for (size_t i = 0; i < size; i++) {
            same = same && (static_cast<size_t>(dbr->getDbKey(i)) == i);
        }
        (void) threads;
        identity = same;
    }

    inline size_t getId(DBKeyType key) const {
        return (identity && static_cast<size_t>(key) < size) ? static_cast<size_t>(key) : reader->getId(key);
    }

private:
    DBReader<DBKeyType> *reader;
    size_t size;
    bool identity;
};

// The identifier of a FASTA header, same result as Util::parseFastaHeader (first word of the
// header, and the accession of the known "db|accession|name" forms), but as a range inside the
// header instead of a new std::string.
struct HeaderId {
    const char *data;
    size_t length;
};

static inline bool headerStartsWith(const char *header, size_t length, size_t offset, const char *prefix, size_t prefixLength) {
    return length >= prefixLength && length - offset >= prefixLength && memcmp(header + offset, prefix, prefixLength) == 0;
}

static inline HeaderId parseFastaHeaderId(const char *header) {
    HeaderId id = {header, 0};
    const size_t length = Util::skipNoneWhitespace(header);
    if (length == 0) {
        return id;
    }
    const size_t offset = headerStartsWith(header, length, 0, "consensus_", 10) ? 10 : 0;
    // all database prefixes have their first '|' as third or fourth character
    const size_t rest = length - offset;
    if (rest >= 3 && (header[offset + 2] == '|' || (rest >= 4 && header[offset + 3] == '|'))) {
        static const struct { const char *prefix; unsigned char length; unsigned char bars; } databases[] = {
            {"cl|", 3, 1}, {"sp|", 3, 1}, {"tr|", 3, 1}, {"gb|", 3, 1}, {"ref|", 4, 1}, {"pdb|", 4, 1}, {"bbs|", 4, 1},
            {"lcl|", 4, 1}, {"pir||", 5, 1}, {"prf||", 5, 1}, {"gnl|", 4, 2}, {"pat|", 4, 2}, {"gi|", 3, 3}
        };
        for (size_t i = 0; i < sizeof(databases) / sizeof(databases[0]); i++) {
            if (headerStartsWith(header, length, offset, databases[i].prefix, databases[i].length) == false) {
                continue;
            }
            size_t start = offset + databases[i].length;
            for (unsigned int bar = 1; bar < databases[i].bars; bar++) {
                const void *next = memchr(header + start, '|', length - start);
                if (next == NULL) {
                    return id; // Util::parseFastaHeader returns an empty string here
                }
                start = static_cast<size_t>(static_cast<const char *>(next) - header) + 1;
            }
            const void *end = memchr(header + start, '|', length - start);
            id.data = header + start;
            id.length = (end != NULL) ? static_cast<size_t>(static_cast<const char *>(end) - header) - start : length - start;
            return id;
        }
    }
    id.data = header + offset;
    id.length = length - offset;
    return id;
}

#endif
