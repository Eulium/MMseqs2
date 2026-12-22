// gen_testdb: writes synthetic but realistic MMseqs2 databases to test and benchmark the parquet
// output of createtsv and convertalis. Portable C++11 without dependencies (Linux, macOS).
//
//   gen_testdb fasta   <out.fasta> <numSeqs> [nucl]        protein (or nucleotide) FASTA for "mmseqs createdb"
//   gen_testdb headers <prefix> <numEntries>               header only DB (prefix.dbtype, prefix_h)
//   gen_testdb <type>  <prefix> <bytes> <numQueries> <numTargets>
//
// result types (the query keys are 0 .. numQueries-1, the target keys 0 .. numTargets-1):
//   aln       alignment result                      aln_bt    alignment result with backtrace
//   aln_tax   alignment + taxid, rank, name (addtaxonomy)
//   pref      prefilter result                      clu       cluster result
//   tax       taxonomy result (taxid, rank, name)   tax_lin   taxonomy result with lineage
//   tax_agg   aggregated taxonomy result (aggregatetax)
//   profile   profile DB (binary, 25 bytes per position)
//   msa       MSA DB (FASTA formatted alignments)
//
// The sequence length of a key is a pure function of the key (seqLength), so that alignments
// generated here fit the sequences of a FASTA file generated with the same tool.
#include <cinttypes>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <string>
#include <vector>

static inline uint64_t mix(uint64_t x) {
    x += 0x9E3779B97F4A7C15ULL;
    x = (x ^ (x >> 30)) * 0xBF58476D1CE4E5B9ULL;
    x = (x ^ (x >> 27)) * 0x94D049BB133111EBULL;
    return x ^ (x >> 31);
}

struct Rng {
    uint64_t s;
    explicit Rng(uint64_t seed) : s(seed) {}
    uint64_t next() { return mix(s++); }
    uint64_t below(uint64_t n) { return next() % n; }
    double uniform() { return (next() >> 11) * (1.0 / 9007199254740992.0); }
};

static uint32_t seqLength(uint64_t key, bool nucl) {
    const uint64_t h = mix(key * 2 + (nucl ? 1 : 0) + 77);
    if (nucl) {
        return 200 + static_cast<uint32_t>(h % 4000);
    }
    // most proteins are a few hundred residues long, some are much longer
    const uint32_t base = 40 + static_cast<uint32_t>(h % 500);
    return (h >> 40) % 20 == 0 ? base + static_cast<uint32_t>((h >> 20) % 2500) : base;
}

static void accession(uint64_t key, char* out) {
    snprintf(out, 16, "A0A%07" PRIX64, key);
}

struct Out {
    FILE* f;
    std::vector<char> buf;
    uint64_t pos;
    explicit Out(const std::string& path) : pos(0) {
        f = fopen(path.c_str(), "wb");
        if (f == NULL) {
            fprintf(stderr, "cannot write %s\n", path.c_str());
            exit(1);
        }
        buf.reserve(1 << 22);
    }
    void put(const char* s, size_t n) {
        buf.insert(buf.end(), s, s + n);
        pos += n;
        if (buf.size() >= (1 << 22) - 65536) {
            flush();
        }
    }
    void put(const std::string& s) { put(s.data(), s.size()); }
    void putc(char c) { put(&c, 1); }
    void flush() {
        if (!buf.empty() && fwrite(buf.data(), 1, buf.size(), f) != buf.size()) {
            fprintf(stderr, "write error\n");
            exit(1);
        }
        buf.clear();
    }
    ~Out() {
        flush();
        fclose(f);
    }
};

static void writeDbtype(const std::string& prefix, int dbtype) {
    Out o(prefix + ".dbtype");
    const int32_t v = dbtype;
    o.put(reinterpret_cast<const char*>(&v), 4);
}

// data + index of one DB, entries are added in key order
struct Db {
    Out data, index;
    Db(const std::string& prefix, int dbtype) : data(prefix), index(prefix + ".index") { writeDbtype(prefix, dbtype); }
    uint64_t start;
    void begin() { start = data.pos; }
    void end(uint64_t key) {
        data.putc('\0');
        char line[96];
        const int n = snprintf(line, sizeof(line), "%" PRIu64 "\t%" PRIu64 "\t%" PRIu64 "\n", key, start, data.pos - start);
        index.put(line, n);
    }
};

static const char AA[] = "LLLLLLLLLLAAAAAAAAGGGGGGGVVVVVVVEEEEEEESSSSSSSIIIIIIKKKKKKRRRRRRDDDDDTTTTTPPPPPNNNNQQQQFFFFYYYMMHHCW";
static const char NT[] = "ACGT";

static void randomSequence(uint64_t key, bool nucl, std::string& out) {
    const uint32_t len = seqLength(key, nucl);
    out.resize(len);
    Rng r(mix(key + (nucl ? 1000003 : 0)) | 1);
    const size_t n = nucl ? 4 : sizeof(AA) - 1;
    const char* alphabet = nucl ? NT : AA;
    for (uint32_t i = 0; i < len; i++) {
        out[i] = alphabet[r.below(n)];
    }
}

static const char* ORGANISMS[] = {"Homo sapiens", "Escherichia coli (strain K12)", "Mus musculus", "Arabidopsis thaliana",
                                  "Saccharomyces cerevisiae (strain ATCC 204508 / S288c)", "Bacillus subtilis (strain 168)",
                                  "Methanocaldococcus jannaschii", "Danio rerio", "uncultured bacterium", "Nematostella vectensis"};
static const char* PROTEINS[] = {"Uncharacterized protein", "ATP synthase subunit alpha", "DNA-directed RNA polymerase subunit beta",
                                 "Ribosome-binding factor A", "MCM family protein", "Predicted protein (Fragment)",
                                 "Elongation factor Tu", "ABC transporter permease", "50S ribosomal protein L2", "Chaperonin GroEL"};

static int headerLine(uint64_t key, char* out, size_t cap) {
    char acc[16];
    accession(key, acc);
    const uint64_t h = mix(key + 5);
    return snprintf(out, cap, "tr|%s|%s_SYNTH %s OS=%s OX=%u GN=g%" PRIu64 " PE=4 SV=1", acc, acc, PROTEINS[h % 10],
                    ORGANISMS[(h >> 8) % 10], static_cast<unsigned>((h >> 16) % 100000), key);
}

static int cmdFasta(const std::string& path, uint64_t n, bool nucl) {
    Out o(path);
    std::string seq;
    char line[512];
    for (uint64_t key = 0; key < n; key++) {
        o.putc('>');
        o.put(line, headerLine(key, line, sizeof(line)));
        o.putc('\n');
        randomSequence(key, nucl, seq);
        o.put(seq);
        o.putc('\n');
    }
    return 0;
}

// header only DB: enough for createtsv to map keys to names (short read like names)
static int cmdHeaders(const std::string& prefix, uint64_t n) {
    writeDbtype(prefix, 0);
    Db h(prefix + "_h", 12);
    char line[128];
    for (uint64_t key = 0; key < n; key++) {
        h.begin();
        int len = snprintf(line, sizeof(line), "SRR%07" PRIu64 ".%" PRIu64 " length=%u\n", 1000000 + key / 4000000, key % 4000000 + 1,
                           static_cast<unsigned>(100 + mix(key) % 151));
        h.data.put(line, len);
        h.end(key);
    }
    return 0;
}

struct Taxon {
    int id;
    const char* rank;
    const char* name;
    const char* lineage;
};
static const Taxon TAXA[] = {
    {0, "no rank", "unclassified", "unclassified"},
    {9606, "species", "Homo sapiens", "-_cellular organisms;d_Eukaryota;k_Metazoa;p_Chordata;c_Mammalia;o_Primates;f_Hominidae;g_Homo;s_Homo sapiens"},
    {562, "species", "Escherichia coli", "-_cellular organisms;d_Bacteria;p_Pseudomonadota;c_Gammaproteobacteria;o_Enterobacterales;f_Enterobacteriaceae;g_Escherichia;s_Escherichia coli"},
    {83333, "strain", "Escherichia coli K-12", "-_cellular organisms;d_Bacteria;p_Pseudomonadota;c_Gammaproteobacteria;o_Enterobacterales;f_Enterobacteriaceae;g_Escherichia;s_Escherichia coli;-_Escherichia coli K-12"},
    {1224, "phylum", "Pseudomonadota", "-_cellular organisms;d_Bacteria;p_Pseudomonadota"},
    {2, "superkingdom", "Bacteria", "-_cellular organisms;d_Bacteria"},
    {2157, "superkingdom", "Archaea", "-_cellular organisms;d_Archaea"},
    {131567, "no rank", "cellular organisms", "-_cellular organisms"},
    {1, "no rank", "root", "-_root"},
    {10090, "species", "Mus musculus", "-_cellular organisms;d_Eukaryota;k_Metazoa;p_Chordata;c_Mammalia;o_Rodentia;f_Muridae;g_Mus;s_Mus musculus"},
    {4932, "species", "Saccharomyces cerevisiae", "-_cellular organisms;d_Eukaryota;k_Fungi;p_Ascomycota;c_Saccharomycetes;o_Saccharomycetales;f_Saccharomycetaceae;g_Saccharomyces;s_Saccharomyces cerevisiae"},
    {1239, "phylum", "Bacillota", "-_cellular organisms;d_Bacteria;p_Bacillota"},
    {1386, "genus", "Bacillus", "-_cellular organisms;d_Bacteria;p_Bacillota;c_Bacilli;o_Bacillales;f_Bacillaceae;g_Bacillus"},
    {3702, "species", "Arabidopsis thaliana", "-_cellular organisms;d_Eukaryota;k_Viridiplantae;p_Streptophyta;c_Magnoliopsida;o_Brassicales;f_Brassicaceae;g_Arabidopsis;s_Arabidopsis thaliana"},
    {10239, "superkingdom", "Viruses", "d_Viruses"},
    {2759, "superkingdom", "Eukaryota", "-_cellular organisms;d_Eukaryota"}};
static const size_t NUM_TAXA = sizeof(TAXA) / sizeof(TAXA[0]);

// number of hits of a query: skewed, mean close to avg
static uint64_t hitCount(Rng& r, double avg) {
    if (r.below(50) == 0) {
        return 0; // queries without hits have empty entries
    }
    const double x = -std::log(1.0 - r.uniform() * 0.999) * avg;
    return static_cast<uint64_t>(x) + 1;
}

struct Hit {
    uint64_t target;
    int score;
    std::string line;
};

static int cmdResult(const std::string& type, const std::string& prefix, uint64_t bytes, uint64_t nq, uint64_t nt) {
    const bool aln = type == "aln" || type == "aln_bt" || type == "aln_tax";
    const bool tax = type == "tax" || type == "tax_lin" || type == "tax_agg";
    int dbtype;
    double lineBytes;
    if (aln) {
        dbtype = 5;
        lineBytes = type == "aln" ? 48 : (type == "aln_bt" ? 62 : 72);
    } else if (type == "pref") {
        dbtype = 7;
        lineBytes = 14;
    } else if (type == "clu") {
        dbtype = 6;
        lineBytes = 8.5;
    } else if (tax) {
        dbtype = 8;
        lineBytes = 1;
    } else if (type == "profile") {
        dbtype = 2;
        lineBytes = 1;
    } else if (type == "msa") {
        dbtype = 11;
        lineBytes = 1;
    } else {
        fprintf(stderr, "unknown type %s\n", type.c_str());
        return 1;
    }
    Db db(prefix, dbtype);
    const double avgHits = std::max(1.0, static_cast<double>(bytes) / (static_cast<double>(nq) * lineBytes));
    Rng r(mix(bytes ^ (nq << 20) ^ nt) | 1);
    char line[1024];
    std::vector<Hit> hits;
    std::string bt, seq;
    for (uint64_t q = 0; q < nq; q++) {
        if ((tax || type == "profile" || type == "msa") && db.data.pos >= bytes) {
            break; // these types have one record per key: stop at the requested size
        }
        db.begin();
        if (aln) {
            const int qLen = static_cast<int>(seqLength(q, false));
            const uint64_t n = hitCount(r, avgHits);
            hits.clear();
            for (uint64_t i = 0; i < n; i++) {
                Hit h;
                h.target = r.below(nt);
                const int tLen = static_cast<int>(seqLength(h.target, false));
                // backtrace: match runs separated by short gaps, I consumes the query, D the target
                bt.clear();
                const int limit = std::min(qLen, tLen);
                const int want = std::max(10, static_cast<int>(limit * (0.3 + 0.7 * r.uniform())));
                int qUsed = 0, tUsed = 0, matches = 0, gaps = 0;
                while (qUsed < want && tUsed < want) {
                    const int room = std::min(want - qUsed, want - tUsed);
                    const int m = std::min(room, 5 + static_cast<int>(r.below(60)));
                    bt += std::to_string(m);
                    bt += 'M';
                    qUsed += m;
                    tUsed += m;
                    matches += m;
                    const int gap = 1 + static_cast<int>(r.below(3));
                    if (qUsed + gap + 5 >= want || tUsed + gap + 5 >= want) {
                        break;
                    }
                    bt += std::to_string(gap);
                    gaps += gap;
                    if (r.below(2) == 0) {
                        bt += 'I';
                        qUsed += gap;
                    } else {
                        bt += 'D';
                        tUsed += gap;
                    }
                }
                const int qStart = static_cast<int>(r.below(static_cast<uint64_t>(qLen - qUsed + 1)));
                const int tStart = static_cast<int>(r.below(static_cast<uint64_t>(tLen - tUsed + 1)));
                // identities are a part of the match columns: seqId = identities / alignment length
                const double seqId = (0.2 + 0.8 * r.uniform() * r.uniform()) * matches / (matches + gaps);
                h.score = std::max(20, static_cast<int>(qUsed * (0.4 + 1.6 * seqId)));
                const double evalue = (i == 0 && r.below(4) == 0) ? 0.0 : std::exp(-0.6 * h.score) * 1e6;
                int len = snprintf(line, sizeof(line), "%" PRIu64 "\t%d\t%.3f\t%.3E\t%d\t%d\t%d\t%d\t%d\t%d", h.target, h.score, seqId,
                                   evalue, qStart, qStart + qUsed - 1, qLen, tStart, tStart + tUsed - 1, tLen);
                h.line.assign(line, len);
                if (type == "aln_bt") {
                    h.line += '\t';
                    h.line += bt;
                } else if (type == "aln_tax") {
                    const Taxon& t = TAXA[mix(h.target) % NUM_TAXA];
                    len = snprintf(line, sizeof(line), "\t%d\t%s\t%s", t.id, t.rank, t.name);
                    h.line.append(line, len);
                }
                h.line += '\n';
                hits.push_back(h);
            }
            // best hit first, like the output of align
            for (size_t i = 1; i < hits.size(); i++) {
                size_t j = i;
                while (j > 0 && hits[j - 1].score < hits[j].score) {
                    std::swap(hits[j - 1], hits[j]);
                    j--;
                }
                if (i > 64) break; // long lists stay partly unsorted, the converters do not care
            }
            for (size_t i = 0; i < hits.size(); i++) {
                db.data.put(hits[i].line);
            }
        } else if (type == "pref") {
            const uint64_t n = hitCount(r, avgHits);
            int score = 60 + static_cast<int>(r.below(400));
            for (uint64_t i = 0; i < n; i++) {
                const int diagonal = static_cast<int>(r.below(2000)) - 1000;
                const int len = snprintf(line, sizeof(line), "%" PRIu64 "\t%d\t%d\n", r.below(nt), score, diagonal);
                db.data.put(line, len);
                score = std::max(5, score - static_cast<int>(r.below(3)));
            }
        } else if (type == "clu") {
            // the representative is the first member, most clusters are small
            int len = snprintf(line, sizeof(line), "%" PRIu64 "\n", q);
            db.data.put(line, len);
            const uint64_t n = r.below(10) < 6 ? 0 : hitCount(r, avgHits * 2.5);
            for (uint64_t i = 0; i < n; i++) {
                len = snprintf(line, sizeof(line), "%" PRIu64 "\n", r.below(nt));
                db.data.put(line, len);
            }
        } else if (tax) {
            const Taxon& t = TAXA[r.below(4) == 0 ? 0 : r.below(NUM_TAXA)];
            int len = snprintf(line, sizeof(line), "%d\t%s\t%s", t.id, t.rank, t.name);
            if (type == "tax_agg") {
                const int total = 1 + static_cast<int>(r.below(400));
                const int assigned = static_cast<int>(r.below(static_cast<uint64_t>(total) + 1));
                const int agree = static_cast<int>(r.below(static_cast<uint64_t>(assigned) + 1));
                const float support = assigned == 0 ? 0.0f : roundf(static_cast<float>(agree) / assigned * 100) / 100;
                len += snprintf(line + len, sizeof(line) - len, "\t%d\t%d\t%d\t%.3f", total, assigned, agree, support);
            }
            if (type == "tax_lin") {
                len += snprintf(line + len, sizeof(line) - len, "\t%s", t.lineage);
            }
            line[len++] = '\n';
            db.data.put(line, len);
        } else if (type == "profile") {
            const uint32_t len = seqLength(q, false);
            for (uint32_t pos = 0; pos < len; pos++) {
                char rec[25];
                const uint64_t h = r.next();
                for (int a = 0; a < 20; a++) {
                    rec[a] = static_cast<char>(static_cast<int>(mix(h + a) % 33) - 20);
                }
                rec[20] = static_cast<char>(h % 20);
                rec[21] = static_cast<char>((h >> 8) % 20);
                rec[22] = static_cast<char>(1 + (h >> 16) % 150);
                rec[23] = static_cast<char>((h >> 24) % 255);
                rec[24] = static_cast<char>((h >> 32) % 255);
                db.data.put(rec, 25);
            }
        } else { // msa
            const uint64_t n = 1 + hitCount(r, 30);
            randomSequence(q, false, seq);
            for (uint64_t i = 0; i < n; i++) {
                const uint64_t member = i == 0 ? q : r.below(nt);
                db.data.putc('>');
                db.data.put(line, headerLine(member, line, sizeof(line)));
                db.data.putc('\n');
                if (i > 0) {
                    // a diverged copy of the first sequence with gaps
                    for (size_t k = 0; k < seq.size(); k++) {
                        const uint64_t x = r.below(20);
                        if (x == 0) seq[k] = '-';
                        else if (x < 4) seq[k] = AA[r.below(sizeof(AA) - 1)];
                    }
                }
                db.data.put(seq);
                db.data.putc('\n');
            }
        }
        db.end(q);
    }
    fprintf(stderr, "%s: %" PRIu64 " bytes\n", prefix.c_str(), db.data.pos);
    return 0;
}

int main(int argc, char** argv) {
    if (argc >= 4 && strcmp(argv[1], "fasta") == 0) {
        return cmdFasta(argv[2], strtoull(argv[3], NULL, 10), argc > 4 && strcmp(argv[4], "nucl") == 0);
    }
    if (argc >= 4 && strcmp(argv[1], "headers") == 0) {
        return cmdHeaders(argv[2], strtoull(argv[3], NULL, 10));
    }
    if (argc >= 6) {
        return cmdResult(argv[1], argv[2], strtoull(argv[3], NULL, 10), strtoull(argv[4], NULL, 10), strtoull(argv[5], NULL, 10));
    }
    fprintf(stderr, "usage: %s fasta <out.fasta> <numSeqs> [nucl]\n"
                    "       %s headers <prefix> <numEntries>\n"
                    "       %s aln|aln_bt|aln_tax|pref|clu|tax|tax_lin|tax_agg|profile|msa <prefix> <bytes> <numQueries> <numTargets>\n",
            argv[0], argv[0], argv[0]);
    return 1;
}
