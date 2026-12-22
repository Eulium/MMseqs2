#include "mmparquet.h"

#include <algorithm>
#include <cerrno>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <limits>
#include <condition_variable>
#include <mutex>
#include <thread>

#include <fcntl.h>
#include <sys/stat.h>
#include <sys/uio.h>
#include <unistd.h>

#include <zstd.h>
#ifdef HAVE_ZLIB
#include <zlib.h>
#endif

#if defined(__x86_64__) || defined(__i386__)
// PCLMUL intrinsics for the CRC: simde only includes the headers the build flags enable. Has to
// come before simd.h, which renames the intrinsics simde emulates.
#include <wmmintrin.h>
#endif
// SIMD through the MMseqs2 wrapper (simde): the vector width is fixed at compile time
// (AVX-512, AVX2, else SSE4.1 which simde maps to NEON on ARM).
#include "simd.h"
#include <simde/x86/sse4.2.h>
#if defined(__x86_64__) || defined(__i386__)
#define MMPARQUET_X86 1
#endif
#if defined(__aarch64__) && (defined(__linux__) || defined(__APPLE__))
#include <arm_acle.h>
#ifdef __linux__
#include <sys/auxv.h>
#endif
#define MMPARQUET_ARM_CRC 1
#endif

#if defined(__BYTE_ORDER__) && __BYTE_ORDER__ != __ORDER_LITTLE_ENDIAN__
#error "mmparquet requires a little endian target"
#endif

#define MMPQ_LIKELY(x) __builtin_expect(!!(x), 1)
#define MMPQ_UNLIKELY(x) __builtin_expect(!!(x), 0)

namespace mmparquet {

namespace {

// ---------------------------------------------------------------------------------------------
// parquet format constants
// ---------------------------------------------------------------------------------------------
enum PhysicalType { PT_BOOLEAN = 0, PT_INT32 = 1, PT_INT64 = 2, PT_INT96 = 3, PT_FLOAT = 4, PT_DOUBLE = 5, PT_BYTE_ARRAY = 6, PT_FIXED = 7 };
enum PqEncoding { ENC_PLAIN = 0, ENC_RLE = 3, ENC_DELTA_BINARY_PACKED = 5,
                  ENC_DELTA_LENGTH_BYTE_ARRAY = 6 };
enum PqCodec { CODEC_UNCOMPRESSED = 0, CODEC_SNAPPY = 1, CODEC_GZIP = 2, CODEC_ZSTD = 6 };
enum PageType { PAGE_DATA = 0, PAGE_INDEX = 1, PAGE_DICTIONARY = 2, PAGE_DATA_V2 = 3 };
enum ConvertedType { CT_UTF8 = 0, CT_UINT_8 = 11, CT_UINT_16 = 12, CT_UINT_32 = 13, CT_INT_8 = 15, CT_INT_16 = 16 };

// thrift compact protocol type ids
enum { T_STOP = 0, T_TRUE = 1, T_FALSE = 2, T_BYTE = 3, T_I16 = 4, T_I32 = 5, T_I64 = 6, T_DOUBLE = 7,
       T_BINARY = 8, T_LIST = 9, T_SET = 10, T_MAP = 11, T_STRUCT = 12 };

template <typename T> inline T load(const uint8_t* p) { T v; memcpy(&v, p, sizeof(T)); return v; }
template <typename T> inline void store(uint8_t* p, T v) { memcpy(p, &v, sizeof(T)); }

inline uint8_t* putVarint(uint8_t* p, uint64_t v) {
    while (v >= 0x80) {
        *p++ = static_cast<uint8_t>(v | 0x80);
        v >>= 7;
    }
    *p++ = static_cast<uint8_t>(v);
    return p;
}
inline uint64_t zigzag(int64_t v) { return (static_cast<uint64_t>(v) << 1) ^ static_cast<uint64_t>(v >> 63); }
inline int64_t unzigzag(uint64_t v) { return static_cast<int64_t>(v >> 1) ^ -static_cast<int64_t>(v & 1); }

// ---------------------------------------------------------------------------------------------
// thrift compact protocol
// ---------------------------------------------------------------------------------------------
struct ThriftOut {
    std::string& s;
    int last;
    int stack[8];
    int depth;
    explicit ThriftOut(std::string& s) : s(s), last(0), depth(0) {}

    void varint(uint64_t v) {
        uint8_t tmp[10];
        uint8_t* e = putVarint(tmp, v);
        s.append(reinterpret_cast<char*>(tmp), static_cast<size_t>(e - tmp));
    }
    void field(int id, int type) {
        const int delta = id - last;
        if (delta > 0 && delta <= 15) {
            s.push_back(static_cast<char>((delta << 4) | type));
        } else {
            s.push_back(static_cast<char>(type));
            varint(zigzag(id));
        }
        last = id;
    }
    void i8(int id, int8_t v) { field(id, T_BYTE); s.push_back(static_cast<char>(v)); }
    void i16(int id, int16_t v) { field(id, T_I16); varint(zigzag(v)); }
    void i32(int id, int32_t v) { field(id, T_I32); varint(zigzag(v)); }
    void i64(int id, int64_t v) { field(id, T_I64); varint(zigzag(v)); }
    void boolean(int id, bool v) { field(id, v ? T_TRUE : T_FALSE); }
    void binary(int id, const char* p, size_t n) { field(id, T_BINARY); varint(n); s.append(p, n); }
    void binary(int id, const std::string& v) { binary(id, v.data(), v.size()); }
    void structBegin(int id) { field(id, T_STRUCT); push(); }
    void push() { stack[depth++] = last; last = 0; }     // also starts a struct that is a list element
    void structEnd() { s.push_back(0); last = stack[--depth]; }
    void listHeader(int elemType, size_t n) {
        if (n < 15) {
            s.push_back(static_cast<char>((n << 4) | static_cast<size_t>(elemType)));
        } else {
            s.push_back(static_cast<char>(0xF0 | elemType));
            varint(n);
        }
    }
    void listBegin(int id, int elemType, size_t n) { field(id, T_LIST); listHeader(elemType, n); }
    // list elements
    void elemI32(int32_t v) { varint(zigzag(v)); }
    void elemI64(int64_t v) { varint(zigzag(v)); }
    void elemBinary(const char* p, size_t n) { varint(n); s.append(p, n); }
    void elemBool(bool v) { s.push_back(v ? 1 : 2); }
};

struct ThriftIn {
    const uint8_t* p;
    const uint8_t* end;
    bool err;
    int last;
    ThriftIn(const uint8_t* p, size_t n) : p(p), end(p + n), err(false), last(0) {}

    uint64_t varint() {
        uint64_t v = 0;
        int shift = 0;
        while (p < end && shift < 64) {
            const uint8_t b = *p++;
            v |= static_cast<uint64_t>(b & 0x7F) << shift;
            if ((b & 0x80) == 0) {
                return v;
            }
            shift += 7;
        }
        err = true;
        return 0;
    }
    int64_t zz() { return unzigzag(varint()); }
    // returns false at the end of the struct
    bool field(int& id, int& type) {
        if (p >= end) {
            err = true;
            return false;
        }
        const uint8_t b = *p++;
        if (b == 0) {
            return false;
        }
        type = b & 0x0F;
        const int delta = b >> 4;
        if (delta == 0) {
            last = static_cast<int>(zz());
        } else {
            last += delta;
        }
        id = last;
        return err == false;
    }
    int structBegin() { const int saved = last; last = 0; return saved; }
    void structEnd(int saved) { last = saved; }
    bool binary(const uint8_t*& data, size_t& n) {
        n = static_cast<size_t>(varint());
        if (err || n > static_cast<size_t>(end - p)) {
            err = true;
            n = 0;
            return false;
        }
        data = p;
        p += n;
        return true;
    }
    std::string str() {
        const uint8_t* d = NULL;
        size_t n = 0;
        binary(d, n);
        return std::string(reinterpret_cast<const char*>(d), n);
    }
    bool listHeader(int& elemType, size_t& n) {
        if (p >= end) {
            err = true;
            n = 0;
            return false;
        }
        const uint8_t b = *p++;
        elemType = b & 0x0F;
        n = b >> 4;
        if (n == 15) {
            n = static_cast<size_t>(varint());
        }
        // every element takes at least one byte
        if (n > static_cast<size_t>(end - p)) {
            err = true;
            n = 0;
        }
        return err == false;
    }
    void skip(int type, int depth = 0) {
        if (err || depth > 32) {
            err = true;
            return;
        }
        switch (type) {
            case T_TRUE:
            case T_FALSE:
                break;
            case T_BYTE:
                if (p < end) { p++; } else { err = true; }
                break;
            case T_I16:
            case T_I32:
            case T_I64:
                varint();
                break;
            case T_DOUBLE:
                if (end - p >= 8) { p += 8; } else { err = true; }
                break;
            case T_BINARY: {
                const uint8_t* d;
                size_t n;
                binary(d, n);
                break;
            }
            case T_LIST:
            case T_SET: {
                int et;
                size_t n;
                if (listHeader(et, n)) {
                    for (size_t i = 0; i < n && !err; i++) {
                        if (et == T_TRUE || et == T_FALSE) {
                            if (p < end) { p++; } else { err = true; }
                        } else {
                            skip(et, depth + 1);
                        }
                    }
                }
                break;
            }
            case T_MAP: {
                const size_t n = static_cast<size_t>(varint());
                if (n > 0) {
                    if (p >= end) { err = true; break; }
                    const uint8_t kv = *p++;
                    for (size_t i = 0; i < n && !err; i++) {
                        skip(kv >> 4, depth + 1);
                        skip(kv & 0x0F, depth + 1);
                    }
                }
                break;
            }
            case T_STRUCT: {
                const int saved = structBegin();
                int id, t;
                while (field(id, t)) {
                    skip(t, depth + 1);
                }
                structEnd(saved);
                break;
            }
            default:
                err = true;
        }
    }
};

// ---------------------------------------------------------------------------------------------
// bit packing and DELTA_BINARY_PACKED
// ---------------------------------------------------------------------------------------------
inline int bitWidth(uint64_t v) { return v == 0 ? 0 : 64 - __builtin_clzll(v); }

// packs n values of w bits each (LSB first), n * w must be a multiple of 8
template <typename U>
inline uint8_t* packBits(const U* v, size_t n, int w, uint8_t* out) {
    if (w == 0) {
        return out;
    }
    if (w == static_cast<int>(sizeof(U) * 8)) {
        memcpy(out, v, n * sizeof(U));
        return out + n * sizeof(U);
    }
    if (w == 8) {
        for (size_t i = 0; i < n; i++) {
            out[i] = static_cast<uint8_t>(v[i]);
        }
        return out + n;
    }
    if (w == 16) {
        for (size_t i = 0; i < n; i++) {
            store<uint16_t>(out + 2 * i, static_cast<uint16_t>(v[i]));
        }
        return out + 2 * n;
    }
    uint64_t acc = 0;
    int bits = 0;
    for (size_t i = 0; i < n; i++) {
        const uint64_t x = static_cast<uint64_t>(v[i]);
        acc |= x << bits;
        bits += w;
        if (bits >= 64) {
            store<uint64_t>(out, acc);
            out += 8;
            bits -= 64;
            acc = bits > 0 ? x >> (w - bits) : 0;
        }
    }
    const int bytes = (bits + 7) / 8;
    for (int i = 0; i < bytes; i++) {
        out[i] = static_cast<uint8_t>(acc >> (8 * i));
    }
    return out + bytes;
}

// unpacks n values of w bits, the caller guarantees that ceil(n * w / 8) bytes are readable
template <typename U>
inline void unpackBits(const uint8_t* in, size_t n, int w, U* out) {
    if (w == 0) {
        for (size_t i = 0; i < n; i++) {
            out[i] = 0;
        }
        return;
    }
    const size_t totalBytes = (n * static_cast<size_t>(w) + 7) / 8;
    const uint64_t mask = w == 64 ? ~0ULL : ((1ULL << w) - 1);
    size_t bitPos = 0;
    for (size_t i = 0; i < n; i++) {
        const size_t byte = bitPos >> 3;
        const int shift = static_cast<int>(bitPos & 7);
        uint64_t lo;
        if (MMPQ_LIKELY(byte + 8 <= totalBytes)) {
            lo = load<uint64_t>(in + byte);
        } else {
            lo = 0;
            memcpy(&lo, in + byte, totalBytes - byte);
        }
        uint64_t x = lo >> shift;
        if (shift + w > 64) {
            // at most one more byte is needed
            x |= static_cast<uint64_t>(in[byte + 8]) << (64 - shift);
        }
        out[i] = static_cast<U>(x & mask);
        bitPos += static_cast<size_t>(w);
    }
}

inline size_t deltaEncodeBound(size_t n, size_t width) {
    return 64 + n * width + (n / 128 + 2) * 16 + 128 * width;
}

// S: signed value type, U: the unsigned type of the same width
template <typename S, typename U>
size_t deltaEncode(const uint8_t* src, size_t n, uint8_t* out) {
    uint8_t* p = out;
    p = putVarint(p, 128);
    p = putVarint(p, 4);
    p = putVarint(p, n);
    if (n == 0) {
        p = putVarint(p, 0);
        return static_cast<size_t>(p - out);
    }
    U prev = load<U>(src);
    p = putVarint(p, zigzag(static_cast<int64_t>(static_cast<S>(prev))));
    size_t i = 1;
    U deltas[128];
    while (i < n) {
        const size_t cnt = std::min<size_t>(128, n - i);
        S mn = std::numeric_limits<S>::max();
        const uint8_t* s = src + i * sizeof(U);
        for (size_t k = 0; k < cnt; k++) {
            const U cur = load<U>(s + k * sizeof(U));
            const U d = static_cast<U>(cur - prev);
            deltas[k] = d;
            prev = cur;
            mn = std::min(mn, static_cast<S>(d));
        }
        p = putVarint(p, zigzag(static_cast<int64_t>(mn)));
        uint8_t* widths = p;
        p += 4;
        for (size_t mb = 0; mb < 4; mb++) {
            const size_t start = mb * 32;
            if (start >= cnt) {
                widths[mb] = 0;
                continue;
            }
            const size_t m = std::min<size_t>(32, cnt - start);
            U all = 0;
            for (size_t j = 0; j < m; j++) {
                const U adj = static_cast<U>(deltas[start + j] - static_cast<U>(mn));
                deltas[start + j] = adj;
                all |= adj;
            }
            for (size_t j = m; j < 32; j++) {
                deltas[start + j] = 0;
            }
            const int w = bitWidth(static_cast<uint64_t>(all));
            widths[mb] = static_cast<uint8_t>(w);
            p = packBits<U>(deltas + start, 32, w, p);
        }
        i += cnt;
    }
    return static_cast<size_t>(p - out);
}

// Decodes a DELTA_BINARY_PACKED run, appends the values to out and returns the consumed bytes
// in consumed. Returns false on corrupt input.
template <typename S, typename U>
bool deltaDecode(const uint8_t* in, size_t len, std::vector<S>& out, size_t& consumed, size_t maxValues) {
    ThriftIn r(in, len); // only used for the varint reader
    const uint64_t blockSize = r.varint();
    const uint64_t miniBlocks = r.varint();
    const uint64_t total = r.varint();
    const int64_t first = r.zz();
    if (r.err || miniBlocks == 0 || miniBlocks > 512 || blockSize == 0 || blockSize % miniBlocks != 0
        || total > maxValues) {
        return false;
    }
    const uint64_t perMini = blockSize / miniBlocks;
    if (perMini == 0 || perMini > 65536 || perMini % 8 != 0) {
        return false;
    }
    const size_t base = out.size();
    out.resize(base + static_cast<size_t>(total));
    if (total == 0) {
        consumed = static_cast<size_t>(r.p - in);
        return true;
    }
    S* dst = out.data() + base;
    U prev = static_cast<U>(first);
    dst[0] = static_cast<S>(prev);
    uint64_t done = 1;
    // some writers compute the deltas of 32 bit columns with 64 bit arithmetic (bit widths > 32):
    // unpack 64 bit values and truncate
    std::vector<uint64_t> tmp(static_cast<size_t>(perMini));
    while (done < total) {
        const U minDelta = static_cast<U>(r.zz());
        if (r.err || static_cast<uint64_t>(r.end - r.p) < miniBlocks) {
            return false;
        }
        const uint8_t* widths = r.p;
        r.p += miniBlocks;
        for (uint64_t mb = 0; mb < miniBlocks && done < total; mb++) {
            const int w = widths[mb];
            if (w > 64) {
                return false;
            }
            const size_t bytes = static_cast<size_t>(perMini) * static_cast<size_t>(w) / 8;
            if (static_cast<size_t>(r.end - r.p) < bytes) {
                return false;
            }
            const size_t take = static_cast<size_t>(std::min<uint64_t>(perMini, total - done));
            if (w == 0) {
                for (size_t j = 0; j < take; j++) {
                    prev = static_cast<U>(prev + minDelta);
                    dst[done + j] = static_cast<S>(prev);
                }
            } else {
                unpackBits<uint64_t>(r.p, static_cast<size_t>(perMini), w, tmp.data());
                for (size_t j = 0; j < take; j++) {
                    prev = static_cast<U>(prev + minDelta + static_cast<U>(tmp[j]));
                    dst[done + j] = static_cast<S>(prev);
                }
            }
            r.p += bytes;
            done += take;
        }
    }
    consumed = static_cast<size_t>(r.p - in);
    return true;
}

// ---------------------------------------------------------------------------------------------
// split block bloom filter
// ---------------------------------------------------------------------------------------------
const uint32_t BLOOM_SALT[8] = {0x47b6137bU, 0x44974d91U, 0x8824ad5bU, 0xa2b7289dU,
                                0x705495c7U, 0x2df1424bU, 0x9efc4947U, 0x5c6bfb31U};

inline void bloomInsert(uint32_t* bits, size_t numBlocks, uint64_t h) {
    uint32_t* b = bits + 8 * static_cast<size_t>(((h >> 32) * numBlocks) >> 32);
    const uint32_t key = static_cast<uint32_t>(h);
    for (int i = 0; i < 8; i++) {
        b[i] |= 1U << ((key * BLOOM_SALT[i]) >> 27);
    }
}

inline bool bloomCheckBlock(const uint32_t* b, uint64_t h) {
    const uint32_t key = static_cast<uint32_t>(h);
    for (int i = 0; i < 8; i++) {
        if ((b[i] & (1U << ((key * BLOOM_SALT[i]) >> 27))) == 0) {
            return false;
        }
    }
    return true;
}

const uint64_t XP1 = 11400714785074694791ULL;
const uint64_t XP2 = 14029467366897019727ULL;
const uint64_t XP3 = 1609587929392839161ULL;
const uint64_t XP4 = 9650029242287828579ULL;
const uint64_t XP5 = 2870177450012600261ULL;
inline uint64_t rotl64(uint64_t x, int r) { return (x << r) | (x >> (64 - r)); }
inline uint64_t xxRound(uint64_t acc, uint64_t input) {
    acc += input * XP2;
    acc = rotl64(acc, 31);
    return acc * XP1;
}
inline uint64_t xxAvalanche(uint64_t h) {
    h ^= h >> 33;
    h *= XP2;
    h ^= h >> 29;
    h *= XP3;
    h ^= h >> 32;
    return h;
}
// XXH64 with seed 0 of a 8 byte and a 4 byte value
inline uint64_t xxhash64of8(uint64_t v) {
    uint64_t h = XP5 + 8;
    h ^= xxRound(0, v);
    h = rotl64(h, 27) * XP1 + XP4;
    return xxAvalanche(h);
}
inline uint64_t xxhash64of4(uint32_t v) {
    uint64_t h = XP5 + 4;
    h ^= static_cast<uint64_t>(v) * XP1;
    h = rotl64(h, 23) * XP2 + XP3;
    return xxAvalanche(h);
}

// ---------------------------------------------------------------------------------------------
// CRC32 (zlib polynomial)
// ---------------------------------------------------------------------------------------------
uint32_t crcTable[8][256];
struct CrcTableInit {
    CrcTableInit() {
        for (uint32_t i = 0; i < 256; i++) {
            uint32_t c = i;
            for (int k = 0; k < 8; k++) {
                c = (c & 1) ? (0xEDB88320U ^ (c >> 1)) : (c >> 1);
            }
            crcTable[0][i] = c;
        }
        for (uint32_t i = 0; i < 256; i++) {
            uint32_t c = crcTable[0][i];
            for (int t = 1; t < 8; t++) {
                c = crcTable[0][c & 0xFF] ^ (c >> 8);
                crcTable[t][i] = c;
            }
        }
    }
} crcTableInit;

// crc is the inverted state
uint32_t crc32Table(const uint8_t* p, size_t len, uint32_t crc) {
    while (len >= 8) {
        const uint64_t v = load<uint64_t>(p) ^ crc;
        crc = crcTable[7][v & 0xFF] ^ crcTable[6][(v >> 8) & 0xFF] ^ crcTable[5][(v >> 16) & 0xFF]
              ^ crcTable[4][(v >> 24) & 0xFF] ^ crcTable[3][(v >> 32) & 0xFF] ^ crcTable[2][(v >> 40) & 0xFF]
              ^ crcTable[1][(v >> 48) & 0xFF] ^ crcTable[0][v >> 56];
        p += 8;
        len -= 8;
    }
    while (len--) {
        crc = crcTable[0][(crc ^ *p++) & 0xFF] ^ (crc >> 8);
    }
    return crc;
}

#ifdef MMPARQUET_X86
// carry-less multiplication folding (Gopal et al., "Fast CRC Computation for Generic Polynomials
// Using PCLMULQDQ Instruction"), len >= 64, processes a multiple of 16 bytes and returns the rest
__attribute__((target("pclmul,sse4.1")))
uint32_t crc32Clmul(const uint8_t* buf, size_t len, uint32_t crc, size_t& rest) {
    const __m128i k1k2 = _mm_set_epi64x(0x01c6e41596LL, 0x0154442bd4LL);
    const __m128i k3k4 = _mm_set_epi64x(0x00ccaa009eLL, 0x01751997d0LL);
    const __m128i k5k0 = _mm_set_epi64x(0x0000000000LL, 0x0163cd6124LL);
    const __m128i poly = _mm_set_epi64x(0x01f7011641LL, 0x01db710641LL);
    __m128i x0, x1, x2, x3, x4, x5, x6, x7, x8, y5, y6, y7, y8;

    x1 = _mm_loadu_si128(reinterpret_cast<const __m128i*>(buf + 0x00));
    x2 = _mm_loadu_si128(reinterpret_cast<const __m128i*>(buf + 0x10));
    x3 = _mm_loadu_si128(reinterpret_cast<const __m128i*>(buf + 0x20));
    x4 = _mm_loadu_si128(reinterpret_cast<const __m128i*>(buf + 0x30));
    x1 = _mm_xor_si128(x1, _mm_cvtsi32_si128(static_cast<int>(crc)));
    x0 = k1k2;
    buf += 64;
    len -= 64;
    while (len >= 64) {
        x5 = _mm_clmulepi64_si128(x1, x0, 0x00);
        x6 = _mm_clmulepi64_si128(x2, x0, 0x00);
        x7 = _mm_clmulepi64_si128(x3, x0, 0x00);
        x8 = _mm_clmulepi64_si128(x4, x0, 0x00);
        x1 = _mm_clmulepi64_si128(x1, x0, 0x11);
        x2 = _mm_clmulepi64_si128(x2, x0, 0x11);
        x3 = _mm_clmulepi64_si128(x3, x0, 0x11);
        x4 = _mm_clmulepi64_si128(x4, x0, 0x11);
        y5 = _mm_loadu_si128(reinterpret_cast<const __m128i*>(buf + 0x00));
        y6 = _mm_loadu_si128(reinterpret_cast<const __m128i*>(buf + 0x10));
        y7 = _mm_loadu_si128(reinterpret_cast<const __m128i*>(buf + 0x20));
        y8 = _mm_loadu_si128(reinterpret_cast<const __m128i*>(buf + 0x30));
        x1 = _mm_xor_si128(_mm_xor_si128(x1, x5), y5);
        x2 = _mm_xor_si128(_mm_xor_si128(x2, x6), y6);
        x3 = _mm_xor_si128(_mm_xor_si128(x3, x7), y7);
        x4 = _mm_xor_si128(_mm_xor_si128(x4, x8), y8);
        buf += 64;
        len -= 64;
    }
    x0 = k3k4;
    x5 = _mm_clmulepi64_si128(x1, x0, 0x00);
    x1 = _mm_clmulepi64_si128(x1, x0, 0x11);
    x1 = _mm_xor_si128(_mm_xor_si128(x1, x2), x5);
    x5 = _mm_clmulepi64_si128(x1, x0, 0x00);
    x1 = _mm_clmulepi64_si128(x1, x0, 0x11);
    x1 = _mm_xor_si128(_mm_xor_si128(x1, x3), x5);
    x5 = _mm_clmulepi64_si128(x1, x0, 0x00);
    x1 = _mm_clmulepi64_si128(x1, x0, 0x11);
    x1 = _mm_xor_si128(_mm_xor_si128(x1, x4), x5);
    while (len >= 16) {
        x2 = _mm_loadu_si128(reinterpret_cast<const __m128i*>(buf));
        x5 = _mm_clmulepi64_si128(x1, x0, 0x00);
        x1 = _mm_clmulepi64_si128(x1, x0, 0x11);
        x1 = _mm_xor_si128(_mm_xor_si128(x1, x2), x5);
        buf += 16;
        len -= 16;
    }
    // fold 128 bits to 64 bits
    x2 = _mm_clmulepi64_si128(x1, x0, 0x10);
    x3 = _mm_setr_epi32(~0, 0, ~0, 0);
    x1 = _mm_srli_si128(x1, 8);
    x1 = _mm_xor_si128(x1, x2);
    x0 = k5k0;
    x2 = _mm_srli_si128(x1, 4);
    x1 = _mm_and_si128(x1, x3);
    x1 = _mm_clmulepi64_si128(x1, x0, 0x00);
    x1 = _mm_xor_si128(x1, x2);
    // Barrett reduction to 32 bits
    x0 = poly;
    x2 = _mm_and_si128(x1, x3);
    x2 = _mm_clmulepi64_si128(x2, x0, 0x10);
    x2 = _mm_and_si128(x2, x3);
    x2 = _mm_clmulepi64_si128(x2, x0, 0x00);
    x1 = _mm_xor_si128(x1, x2);
    rest = len;
    return static_cast<uint32_t>(_mm_extract_epi32(x1, 1));
}
#endif

#ifdef MMPARQUET_ARM_CRC
// ARMv8 CRC32 instructions, detected at run time on Linux (HWCAP_CRC32 is bit 7 of AT_HWCAP)

__attribute__((target("+crc")))
uint32_t crc32Arm(const uint8_t* p, size_t len, uint32_t crc) {
    // three independent streams would be faster still, one chain already runs at several GB/s
    while (len >= 32) {
        crc = __crc32d(crc, load<uint64_t>(p));
        crc = __crc32d(crc, load<uint64_t>(p + 8));
        crc = __crc32d(crc, load<uint64_t>(p + 16));
        crc = __crc32d(crc, load<uint64_t>(p + 24));
        p += 32;
        len -= 32;
    }
    while (len >= 8) {
        crc = __crc32d(crc, load<uint64_t>(p));
        p += 8;
        len -= 8;
    }
    while (len--) {
        crc = __crc32b(crc, *p++);
    }
    return crc;
}
#endif

// The hardware CRC is only used if the CPU supports it and if it reproduces the table based CRC
// on a test buffer (checked once at start up).
enum CrcKind { CRC_TABLE, CRC_CLMUL, CRC_ARM };

uint32_t crc32With(CrcKind kind, const uint8_t* data, size_t len, uint32_t crc) {
    (void) kind;
#ifdef MMPARQUET_X86
    if (kind == CRC_CLMUL && len >= 64) {
        size_t rest = 0;
        crc = crc32Clmul(data, len, crc, rest);
        data += len - rest;
        len = rest;
    }
#endif
#ifdef MMPARQUET_ARM_CRC
    if (kind == CRC_ARM) {
        return crc32Arm(data, len, crc);
    }
#endif
    return crc32Table(data, len, crc);
}

CrcKind detectCrc() {
    CrcKind kind = CRC_TABLE;
#ifdef MMPARQUET_X86
    __builtin_cpu_init();
    if (__builtin_cpu_supports("pclmul") && __builtin_cpu_supports("sse4.1")) {
        kind = CRC_CLMUL;
    }
#endif
#ifdef MMPARQUET_ARM_CRC
#ifdef __linux__
    if ((getauxval(AT_HWCAP) & (1UL << 7)) != 0) {
        kind = CRC_ARM;
    }
#else
    kind = CRC_ARM; // every Apple silicon CPU has the CRC32 instructions
#endif
#endif
    if (kind != CRC_TABLE) {
        uint8_t buf[1100];
        uint32_t x = 12345;
        for (size_t i = 0; i < sizeof(buf); i++) {
            x = x * 1664525U + 1013904223U;
            buf[i] = static_cast<uint8_t>(x >> 24);
        }
        static const size_t lens[] = {1, 7, 63, 64, 65, 79, 80, 127, 128, 129, 191, 255, 256, 1000, 1100};
        for (size_t i = 0; i < sizeof(lens) / sizeof(lens[0]); i++) {
            const uint32_t seed = static_cast<uint32_t>(0xFFFFFFFFU - i * 977);
            if (crc32With(kind, buf + (i & 3), lens[i] - (i & 3), seed) != crc32Table(buf + (i & 3), lens[i] - (i & 3), seed)) {
                return CRC_TABLE;
            }
        }
    }
    return kind;
}
const CrcKind crcKind = detectCrc();

// ---------------------------------------------------------------------------------------------
// misc helpers
// ---------------------------------------------------------------------------------------------

// The first 8 bytes of a string as a big endian number (shorter strings are padded with zeros):
// if the keys of two strings differ, their order is the lexicographic order of the strings.
inline uint64_t prefixKey(const uint8_t* s, size_t len) {
    uint64_t v = 0;
    if (MMPQ_LIKELY(len >= 8)) {
        memcpy(&v, s, 8); // fixed size: a single load (a copy of variable size is far more expensive)
        return __builtin_bswap64(v);
    }
    for (size_t i = 0; i < len; i++) {
        v |= static_cast<uint64_t>(s[i]) << (56 - 8 * i);
    }
    return v;
}
// Lexicographic order of two byte strings (unsigned bytes, a prefix sorts first). Compares 8 bytes
// per step without a call to memcmp: the strings of a column often share a long prefix.
inline bool bytesLess(const uint8_t* a, size_t la, const uint8_t* b, size_t lb) {
    while (la >= 8 && lb >= 8) {
        uint64_t x, y;
        memcpy(&x, a, 8);
        memcpy(&y, b, 8);
        if (x != y) {
            return __builtin_bswap64(x) < __builtin_bswap64(y);
        }
        a += 8;
        b += 8;
        la -= 8;
        lb -= 8;
    }
    // zero padded keys: equal keys mean that the shorter rest is a prefix of the longer one
    const uint64_t x = prefixKey(a, la);
    const uint64_t y = prefixKey(b, lb);
    return x != y ? x < y : la < lb;
}
// The first 16 bytes of a string as two big endian numbers, padded with zeros. If the keys of two
// strings differ, the order of the keys is the lexicographic order of the strings. Equal keys of
// two strings of the same length of at most 16 bytes mean equal strings.
struct PrefixKey16 {
    uint64_t hi, lo;
};
inline PrefixKey16 prefixKey16(const uint8_t* s, size_t len) {
    PrefixKey16 k;
    if (MMPQ_LIKELY(len >= 16)) {
        uint64_t a, b;
        memcpy(&a, s, 8);
        memcpy(&b, s + 8, 8);
        k.hi = __builtin_bswap64(a);
        k.lo = __builtin_bswap64(b);
    } else if (len > 8) {
        // bytes 8..len: the 8 bytes that end at the end of the string, shifted to the front
        uint64_t a, b;
        memcpy(&a, s, 8);
        memcpy(&b, s + len - 8, 8);
        k.hi = __builtin_bswap64(a);
        k.lo = __builtin_bswap64(b) << (8 * (16 - len));
    } else {
        k.hi = prefixKey(s, len);
        k.lo = 0;
    }
    return k;
}
inline bool keyLess(const PrefixKey16& a, const PrefixKey16& b) {
    return a.hi < b.hi || (a.hi == b.hi && a.lo < b.lo);
}
inline bool keyEqual(const PrefixKey16& a, const PrefixKey16& b) {
    return a.hi == b.hi && a.lo == b.lo;
}

int physicalType(Type t) {
    switch (t) {
        case TYPE_INT8:
        case TYPE_UINT8:
        case TYPE_INT16:
        case TYPE_UINT32:
        case TYPE_INT32: return PT_INT32;
        case TYPE_INT64: return PT_INT64;
        case TYPE_FLOAT: return PT_FLOAT;
        case TYPE_DOUBLE: return PT_DOUBLE;
        case TYPE_STRING: return PT_BYTE_ARRAY;
    }
    return PT_INT32;
}

uint32_t typeWidth(Type t) {
    switch (t) {
        case TYPE_INT64:
        case TYPE_DOUBLE: return 8;
        case TYPE_STRING: return 0;
        default: return 4;
    }
}

// lower bound of a string for the statistics: a prefix that ends on a UTF-8 character boundary
size_t truncatedMinLength(const uint8_t* s, size_t len, size_t maxLen) {
    if (len <= maxLen) {
        return len;
    }
    size_t n = maxLen;
    while (n > 0 && (s[n] & 0xC0) == 0x80) {
        n--;
    }
    return n == 0 ? maxLen : n;
}

// upper bound of a string for the statistics: a prefix with its last ASCII character incremented.
// Returns false if the value is stored as is (exact).
bool truncatedMax(const uint8_t* s, size_t len, size_t maxLen, std::string& out) {
    if (len <= maxLen) {
        out.assign(reinterpret_cast<const char*>(s), len);
        return false;
    }
    size_t n = truncatedMinLength(s, len, maxLen);
    while (n > 0) {
        if (s[n - 1] < 0x7F) {
            out.assign(reinterpret_cast<const char*>(s), n);
            out[n - 1] = static_cast<char>(s[n - 1] + 1);
            return true;
        }
        n--;
    }
    out.assign(reinterpret_cast<const char*>(s), len);
    return false;
}

// ---------------------------------------------------------------------------------------------
// SIMD kernels: min/max of a page and bloom filter insertion
//
// Built on simd.h like the rest of MMseqs2: AVX-512, AVX2 or SSE4.1 width from the compile flags,
// NEON on ARM through simde. MMPARQUET_SIMD=scalar in the environment selects portable loops.
// ---------------------------------------------------------------------------------------------
struct Kernels {
    const char* name;
    // lo/hi are updated with the minimum/maximum of n values, NaN values are ignored
    void (*minMaxI32)(const uint8_t* p, size_t n, int32_t& lo, int32_t& hi);
    void (*minMaxI64)(const uint8_t* p, size_t n, int64_t& lo, int64_t& hi);
    void (*minMaxF32)(const uint8_t* p, size_t n, float& lo, float& hi);
    void (*minMaxF64)(const uint8_t* p, size_t n, double& lo, double& hi);
    void (*bloomAdd)(uint32_t* bits, size_t numBlocks, const uint64_t* hashes, size_t n);
};

template <typename T>
void minMaxScalar(const uint8_t* p, size_t n, T& lo, T& hi) {
    T l = lo, h = hi;
    for (size_t i = 0; i < n; i++) {
        const T v = load<T>(p + i * sizeof(T));
        l = v < l ? v : l;
        h = v > h ? v : h;
    }
    lo = l;
    hi = h;
}

inline uint32_t* bloomBlock(uint32_t* bits, size_t numBlocks, uint64_t h) {
    return bits + 8 * static_cast<size_t>(((h >> 32) * numBlocks) >> 32);
}

void bloomAddScalar(uint32_t* bits, size_t numBlocks, const uint64_t* hashes, size_t n) {
    for (size_t i = 0; i < n; i++) {
        if (i + 8 < n) {
            __builtin_prefetch(bloomBlock(bits, numBlocks, hashes[i + 8]), 1);
        }
        bloomInsert(bits, numBlocks, hashes[i]);
    }
}

// vector loop with two accumulators, the rest is done by the scalar loop
#define MMPQ_MINMAX_KERNEL(NAME, T, VEC, N, LOAD, SET1, MIN, MAX, STORE)                            \
    void NAME(const uint8_t* p, size_t n, T& lo, T& hi) {                                           \
        size_t i = 0;                                                                               \
        if (n >= 2 * N) {                                                                           \
            VEC l0 = SET1(lo), h0 = SET1(hi), l1 = l0, h1 = h0;                                     \
            for (; i + 2 * N <= n; i += 2 * N) {                                                    \
                const VEC a = LOAD(p + i * sizeof(T));                                              \
                const VEC b = LOAD(p + (i + N) * sizeof(T));                                        \
                l0 = MIN(a, l0);                                                                    \
                h0 = MAX(a, h0);                                                                    \
                l1 = MIN(b, l1);                                                                    \
                h1 = MAX(b, h1);                                                                    \
            }                                                                                       \
            l0 = MIN(l1, l0);                                                                       \
            h0 = MAX(h1, h0);                                                                       \
            T tl[N], th[N];                                                                         \
            STORE(tl, l0);                                                                          \
            STORE(th, h0);                                                                          \
            for (size_t k = 0; k < N; k++) {                                                        \
                lo = tl[k] < lo ? tl[k] : lo;                                                       \
                hi = th[k] > hi ? th[k] : hi;                                                       \
            }                                                                                       \
        }                                                                                           \
        minMaxScalar<T>(p + i * sizeof(T), n - i, lo, hi);                                          \
    }

// The kernels use the vector width of simd.h (simd_int/simd_float and its wrappers where simd.h
// has them). simd.h has no 64 bit integer or double min/max and no NaN safe float min/max, those
// are written with the intrinsics of the selected width.
// Float min/max by compare and blend: a NaN compares false and leaves the accumulator unchanged.
#define MMPQ_LOADI(p) simdi_loadu(reinterpret_cast<const simd_int*>(p))
#define MMPQ_STOREI(d, v) simdi_storeu(reinterpret_cast<simd_int*>(d), v)
#define MMPQ_LOADF(p) simdf32_loadu(reinterpret_cast<const float*>(p))
#if defined(AVX512)
#define MMPQ_SIMD_NAME "avx512"
#define MMPQ_VD __m512d
#define MMPQ_NI64 8
#define MMPQ_SET1_I64(x) _mm512_set1_epi64(x)
#define MMPQ_SET1_PD(x) _mm512_set1_pd(x)
#define MMPQ_LOADD(p) _mm512_loadu_pd(reinterpret_cast<const double*>(p))
#define MMPQ_STORED(d, v) _mm512_storeu_pd(d, v)
inline simd_int min32(simd_int a, simd_int b) { return _mm512_min_epi32(a, b); }
inline simd_int min64(simd_int a, simd_int b) { return _mm512_min_epi64(a, b); }
inline simd_int max64(simd_int a, simd_int b) { return _mm512_max_epi64(a, b); }
inline simd_float minPs(simd_float v, simd_float acc) { return _mm512_mask_blend_ps(_mm512_cmp_ps_mask(v, acc, _CMP_LT_OQ), acc, v); }
inline simd_float maxPs(simd_float v, simd_float acc) { return _mm512_mask_blend_ps(_mm512_cmp_ps_mask(v, acc, _CMP_GT_OQ), acc, v); }
inline __m512d minPd(__m512d v, __m512d acc) { return _mm512_mask_blend_pd(_mm512_cmp_pd_mask(v, acc, _CMP_LT_OQ), acc, v); }
inline __m512d maxPd(__m512d v, __m512d acc) { return _mm512_mask_blend_pd(_mm512_cmp_pd_mask(v, acc, _CMP_GT_OQ), acc, v); }
#elif defined(AVX2)
#define MMPQ_SIMD_NAME "avx2"
#define MMPQ_VD __m256d
#define MMPQ_NI64 4
#define MMPQ_SET1_I64(x) _mm256_set1_epi64x(x)
#define MMPQ_SET1_PD(x) _mm256_set1_pd(x)
#define MMPQ_LOADD(p) _mm256_loadu_pd(reinterpret_cast<const double*>(p))
#define MMPQ_STORED(d, v) _mm256_storeu_pd(d, v)
inline simd_int min32(simd_int a, simd_int b) { return _mm256_min_epi32(a, b); }
inline simd_int min64(simd_int a, simd_int b) { return _mm256_blendv_epi8(a, b, _mm256_cmpgt_epi64(a, b)); }
inline simd_int max64(simd_int a, simd_int b) { return _mm256_blendv_epi8(b, a, _mm256_cmpgt_epi64(a, b)); }
inline simd_float minPs(simd_float v, simd_float acc) { return simdf32_blendv_ps(acc, v, _mm256_cmp_ps(v, acc, _CMP_LT_OQ)); }
inline simd_float maxPs(simd_float v, simd_float acc) { return simdf32_blendv_ps(acc, v, _mm256_cmp_ps(v, acc, _CMP_GT_OQ)); }
inline __m256d minPd(__m256d v, __m256d acc) { return _mm256_blendv_pd(acc, v, _mm256_cmp_pd(v, acc, _CMP_LT_OQ)); }
inline __m256d maxPd(__m256d v, __m256d acc) { return _mm256_blendv_pd(acc, v, _mm256_cmp_pd(v, acc, _CMP_GT_OQ)); }
#else
#if defined(SIMDE_ARM_NEON_A64V8_NATIVE)
#define MMPQ_SIMD_NAME "neon"
#else
#define MMPQ_SIMD_NAME "sse4.1"
#endif
#define MMPQ_VD __m128d
#define MMPQ_NI64 2
#define MMPQ_SET1_I64(x) _mm_set1_epi64x(x)
#define MMPQ_SET1_PD(x) _mm_set1_pd(x)
#define MMPQ_LOADD(p) _mm_loadu_pd(reinterpret_cast<const double*>(p))
#define MMPQ_STORED(d, v) _mm_storeu_pd(d, v)
inline simd_int min32(simd_int a, simd_int b) { return _mm_min_epi32(a, b); }
inline simd_int min64(simd_int a, simd_int b) { return _mm_blendv_epi8(a, b, _mm_cmpgt_epi64(a, b)); }
inline simd_int max64(simd_int a, simd_int b) { return _mm_blendv_epi8(b, a, _mm_cmpgt_epi64(a, b)); }
inline simd_float minPs(simd_float v, simd_float acc) { return _mm_blendv_ps(acc, v, _mm_cmplt_ps(v, acc)); }
inline simd_float maxPs(simd_float v, simd_float acc) { return _mm_blendv_ps(acc, v, _mm_cmpgt_ps(v, acc)); }
inline __m128d minPd(__m128d v, __m128d acc) { return _mm_blendv_pd(acc, v, _mm_cmplt_pd(v, acc)); }
inline __m128d maxPd(__m128d v, __m128d acc) { return _mm_blendv_pd(acc, v, _mm_cmpgt_pd(v, acc)); }
#endif
inline simd_int max32(simd_int a, simd_int b) { return simdi32_max(a, b); }

MMPQ_MINMAX_KERNEL(minMaxI32Simd, int32_t, simd_int, VECSIZE_INT, MMPQ_LOADI, simdi32_set, min32, max32, MMPQ_STOREI)
MMPQ_MINMAX_KERNEL(minMaxI64Simd, int64_t, simd_int, MMPQ_NI64, MMPQ_LOADI, MMPQ_SET1_I64, min64, max64, MMPQ_STOREI)
MMPQ_MINMAX_KERNEL(minMaxF32Simd, float, simd_float, VECSIZE_FLOAT, MMPQ_LOADF, simdf32_set, minPs, maxPs, simdf32_storeu)
MMPQ_MINMAX_KERNEL(minMaxF64Simd, double, MMPQ_VD, MMPQ_NI64, MMPQ_LOADD, MMPQ_SET1_PD, minPd, maxPd, MMPQ_STORED)

#if defined(AVX2) || defined(AVX512)
// one 256 bit block per value: the eight words are set with one multiply, shift and or
void bloomAddSimd(uint32_t* bits, size_t numBlocks, const uint64_t* hashes, size_t n) {
    const __m256i salt = _mm256_loadu_si256(reinterpret_cast<const __m256i*>(BLOOM_SALT));
    const __m256i ones = _mm256_set1_epi32(1);
    for (size_t i = 0; i < n; i++) {
        if (i + 8 < n) {
            __builtin_prefetch(bloomBlock(bits, numBlocks, hashes[i + 8]), 1);
        }
        uint32_t* b = bloomBlock(bits, numBlocks, hashes[i]);
        const __m256i key = _mm256_set1_epi32(static_cast<int>(static_cast<uint32_t>(hashes[i])));
        const __m256i mask = _mm256_sllv_epi32(ones, _mm256_srli_epi32(_mm256_mullo_epi32(key, salt), 27));
        _mm256_storeu_si256(reinterpret_cast<__m256i*>(b), _mm256_or_si256(_mm256_loadu_si256(reinterpret_cast<const __m256i*>(b)), mask));
    }
}
#elif defined(SIMDE_ARM_NEON_A64V8_NATIVE)
// SSE has no per lane variable shift, NEON does
void bloomAddSimd(uint32_t* bits, size_t numBlocks, const uint64_t* hashes, size_t n) {
    const uint32x4_t salt0 = vld1q_u32(BLOOM_SALT);
    const uint32x4_t salt1 = vld1q_u32(BLOOM_SALT + 4);
    const uint32x4_t ones = vdupq_n_u32(1);
    for (size_t i = 0; i < n; i++) {
        if (i + 8 < n) {
            __builtin_prefetch(bloomBlock(bits, numBlocks, hashes[i + 8]), 1);
        }
        uint32_t* b = bloomBlock(bits, numBlocks, hashes[i]);
        const uint32x4_t key = vdupq_n_u32(static_cast<uint32_t>(hashes[i]));
        const uint32x4_t m0 = vshlq_u32(ones, vreinterpretq_s32_u32(vshrq_n_u32(vmulq_u32(key, salt0), 27)));
        const uint32x4_t m1 = vshlq_u32(ones, vreinterpretq_s32_u32(vshrq_n_u32(vmulq_u32(key, salt1), 27)));
        vst1q_u32(b, vorrq_u32(vld1q_u32(b), m0));
        vst1q_u32(b + 4, vorrq_u32(vld1q_u32(b + 4), m1));
    }
}
#else
#define bloomAddSimd bloomAddScalar
#endif

const Kernels KERNELS_SIMD = {MMPQ_SIMD_NAME, minMaxI32Simd, minMaxI64Simd, minMaxF32Simd, minMaxF64Simd, bloomAddSimd};
const Kernels KERNELS_SCALAR = {"scalar", minMaxScalar<int32_t>, minMaxScalar<int64_t>, minMaxScalar<float>,
                                minMaxScalar<double>, bloomAddScalar};

// MMPARQUET_SIMD=scalar in the environment selects the portable loops (for tests)
const Kernels* selectKernels() {
    const char* env = getenv("MMPARQUET_SIMD");
    return (env != NULL && strcmp(env, "scalar") == 0) ? &KERNELS_SCALAR : &KERNELS_SIMD;
}
const Kernels* const kernels = selectKernels();

// min/max of a page of floats: false if all values are NaN
template <typename T>
inline bool floatMinMax(void (*kernel)(const uint8_t*, size_t, T&, T&), const uint8_t* buf, size_t n, T& mn, T& mx) {
    T lo = std::numeric_limits<T>::infinity();
    T hi = -std::numeric_limits<T>::infinity();
    kernel(buf, n, lo, hi);
    if (!(lo <= hi)) {
        return false;
    }
    // -0.0 and +0.0 compare equal: the minimum is written as -0.0, the maximum as +0.0
    mn = lo == 0 ? static_cast<T>(-0.0) : lo;
    mx = hi == 0 ? static_cast<T>(0.0) : hi;
    return true;
}

// typed comparison of two fixed width values given as raw bits
inline bool fixedLess(int physical, uint64_t a, uint64_t b) {
    switch (physical) {
        case PT_INT32: return static_cast<int32_t>(a) < static_cast<int32_t>(b);
        case PT_INT64: return static_cast<int64_t>(a) < static_cast<int64_t>(b);
        case PT_FLOAT: {
            float x, y;
            const uint32_t a32 = static_cast<uint32_t>(a), b32 = static_cast<uint32_t>(b);
            memcpy(&x, &a32, 4);
            memcpy(&y, &b32, 4);
            return x < y;
        }
        default: {
            double x, y;
            memcpy(&x, &a, 8);
            memcpy(&y, &b, 8);
            return x < y;
        }
    }
}

} // namespace

// ---------------------------------------------------------------------------------------------
// public helpers
// ---------------------------------------------------------------------------------------------
const char* typeName(Type type) {
    switch (type) {
        case TYPE_INT8: return "int8";
        case TYPE_UINT8: return "uint8";
        case TYPE_INT16: return "int16";
        case TYPE_UINT32: return "uint32";
        case TYPE_INT32: return "int32";
        case TYPE_INT64: return "int64";
        case TYPE_FLOAT: return "float";
        case TYPE_DOUBLE: return "double";
        case TYPE_STRING: return "string";
    }
    return "unknown";
}

uint32_t crc32(const uint8_t* data, size_t len, uint32_t crc) {
    return ~crc32With(crcKind, data, len, ~crc);
}

const char* simdName() { return kernels->name; }

bool simdSelfTest() {
    // every kernel against the portable loops, on all lengths around the vector sizes
    std::vector<uint8_t> buf(8 * 300 + 3);
    uint64_t x = 88172645463325252ULL;
    bool ok = true;
    for (int round = 0; round < 60 && ok; round++) {
        for (size_t i = 0; i < buf.size(); i++) {
            x ^= x << 13;
            x ^= x >> 7;
            x ^= x << 17;
            buf[i] = static_cast<uint8_t>(x >> 32);
        }
        const size_t n = round < 40 ? static_cast<size_t>(round) : 40 + static_cast<size_t>(x % 260);
        const uint8_t* p = buf.data() + (round % 4);
        // floats: small exponents, NaN, infinities and zeros of both signs
        std::vector<float> f(n);
        std::vector<double> d(n);
        for (size_t i = 0; i < n; i++) {
            const int32_t r = load<int32_t>(p + i * 4);
            f[i] = static_cast<float>(r % 1000) / 8.0f;
            d[i] = static_cast<double>(load<int64_t>(p + i * 8) % 100000) / 16.0;
            if ((r & 31) == 3 || round % 7 == 6) {
                f[i] = std::numeric_limits<float>::quiet_NaN();
                d[i] = std::numeric_limits<double>::quiet_NaN();
            } else if ((r & 31) == 4) {
                f[i] = -0.0f;
                d[i] = 0.0;
            } else if ((r & 63) == 5) {
                f[i] = -std::numeric_limits<float>::infinity();
                d[i] = std::numeric_limits<double>::infinity();
            }
        }
        {
            int32_t a = std::numeric_limits<int32_t>::max(), b = std::numeric_limits<int32_t>::min(), c = a, e = b;
            kernels->minMaxI32(p, n, a, b);
            minMaxScalar<int32_t>(p, n, c, e);
            if (a != c || b != e) {
                fprintf(stderr, "mmparquet: SIMD kernel %s (%s) differs from the portable loop, n = %zu\n", "minMaxI32", kernels->name, n);
                ok = false;
            }
        }
        {
            int64_t a = std::numeric_limits<int64_t>::max(), b = std::numeric_limits<int64_t>::min(), c = a, e = b;
            kernels->minMaxI64(p, n, a, b);
            minMaxScalar<int64_t>(p, n, c, e);
            if (a != c || b != e) {
                fprintf(stderr, "mmparquet: SIMD kernel %s (%s) differs from the portable loop, n = %zu\n", "minMaxI64", kernels->name, n);
                ok = false;
            }
        }
        {
            float a = std::numeric_limits<float>::infinity(), b = -a, c = a, e = b;
            kernels->minMaxF32(reinterpret_cast<const uint8_t*>(f.data()), n, a, b);
            minMaxScalar<float>(reinterpret_cast<const uint8_t*>(f.data()), n, c, e);
            if (a != c || b != e) {
                fprintf(stderr, "mmparquet: SIMD kernel %s (%s) differs from the portable loop, n = %zu\n", "minMaxF32", kernels->name, n);
                ok = false;
            }
        }
        {
            double a = std::numeric_limits<double>::infinity(), b = -a, c = a, e = b;
            kernels->minMaxF64(reinterpret_cast<const uint8_t*>(d.data()), n, a, b);
            minMaxScalar<double>(reinterpret_cast<const uint8_t*>(d.data()), n, c, e);
            if (a != c || b != e) {
                fprintf(stderr, "mmparquet: SIMD kernel %s (%s) differs from the portable loop, n = %zu\n", "minMaxF64", kernels->name, n);
                ok = false;
            }
        }
        {
            const size_t blocks = static_cast<size_t>(1) << (round % 6);
            std::vector<uint32_t> f1(blocks * 8, 0), f2(blocks * 8, 0);
            std::vector<uint64_t> h(n);
            for (size_t i = 0; i < n; i++) {
                h[i] = xxhash64of8(load<uint64_t>(p + i * 8));
            }
            kernels->bloomAdd(f1.data(), blocks, h.data(), n);
            bloomAddScalar(f2.data(), blocks, h.data(), n);
            ok = ok && f1 == f2;
        }
    }
    return ok;
}

namespace {
// the part of xxHash64 behind the 32 byte stripes: all of the hash for inputs shorter than 32 bytes
inline uint64_t xxFinish(uint64_t h, const uint8_t* p, const uint8_t* end, size_t len) {
    h += static_cast<uint64_t>(len);
    while (p + 8 <= end) {
        h ^= xxRound(0, load<uint64_t>(p));
        h = rotl64(h, 27) * XP1 + XP4;
        p += 8;
    }
    if (p + 4 <= end) {
        h ^= static_cast<uint64_t>(load<uint32_t>(p)) * XP1;
        h = rotl64(h, 23) * XP2 + XP3;
        p += 4;
    }
    while (p < end) {
        h ^= static_cast<uint64_t>(*p++) * XP5;
        h = rotl64(h, 11) * XP1;
    }
    return xxAvalanche(h);
}

// short strings (accessions, keys) are hashed without a function call
inline uint64_t xxhash64Inline(const uint8_t* s, size_t len) {
    return len < 32 ? xxFinish(XP5, s, s + len, len) : xxhash64(s, len, 0);
}
} // namespace

uint64_t xxhash64(const void* data, size_t len, uint64_t seed) {
    const uint8_t* p = static_cast<const uint8_t*>(data);
    const uint8_t* end = p + len;
    uint64_t h;
    if (len >= 32) {
        uint64_t v1 = seed + XP1 + XP2;
        uint64_t v2 = seed + XP2;
        uint64_t v3 = seed;
        uint64_t v4 = seed - XP1;
        const uint8_t* limit = end - 32;
        do {
            v1 = xxRound(v1, load<uint64_t>(p));
            v2 = xxRound(v2, load<uint64_t>(p + 8));
            v3 = xxRound(v3, load<uint64_t>(p + 16));
            v4 = xxRound(v4, load<uint64_t>(p + 24));
            p += 32;
        } while (p <= limit);
        h = rotl64(v1, 1) + rotl64(v2, 7) + rotl64(v3, 12) + rotl64(v4, 18);
        h = (h ^ xxRound(0, v1)) * XP1 + XP4;
        h = (h ^ xxRound(0, v2)) * XP1 + XP4;
        h = (h ^ xxRound(0, v3)) * XP1 + XP4;
        h = (h ^ xxRound(0, v4)) * XP1 + XP4;
    } else {
        h = seed + XP5;
    }
    return xxFinish(h, p, end, len);
}

// ---------------------------------------------------------------------------------------------
// snappy
// ---------------------------------------------------------------------------------------------
size_t snappyMaxCompressedLength(size_t n) { return 32 + n + n / 6; }

namespace {
inline uint32_t snappyHash(uint32_t bytes, int shift) { return (bytes * 0x1e35a7bdU) >> shift; }

inline uint8_t* snappyEmitLiteral(uint8_t* op, const uint8_t* lit, size_t len) {
    const size_t n = len - 1;
    if (n < 60) {
        *op++ = static_cast<uint8_t>(n << 2);
    } else if (n < 256) {
        *op++ = 60 << 2;
        *op++ = static_cast<uint8_t>(n);
    } else if (n < 65536) {
        *op++ = 61 << 2;
        store<uint16_t>(op, static_cast<uint16_t>(n));
        op += 2;
    } else if (n < 16777216) {
        *op++ = 62 << 2;
        op[0] = static_cast<uint8_t>(n);
        op[1] = static_cast<uint8_t>(n >> 8);
        op[2] = static_cast<uint8_t>(n >> 16);
        op += 3;
    } else {
        *op++ = 63 << 2;
        store<uint32_t>(op, static_cast<uint32_t>(n));
        op += 4;
    }
    memcpy(op, lit, len);
    return op + len;
}

inline uint8_t* snappyEmitCopyUpTo64(uint8_t* op, size_t offset, size_t len) {
    if (len < 12 && offset < 2048) {
        *op++ = static_cast<uint8_t>(1 | ((len - 4) << 2) | ((offset >> 8) << 5));
        *op++ = static_cast<uint8_t>(offset);
    } else {
        *op++ = static_cast<uint8_t>(2 | ((len - 1) << 2));
        store<uint16_t>(op, static_cast<uint16_t>(offset));
        op += 2;
    }
    return op;
}

inline uint8_t* snappyEmitCopy(uint8_t* op, size_t offset, size_t len) {
    if (MMPQ_LIKELY(len <= 64)) {
        return snappyEmitCopyUpTo64(op, offset, len);
    }
    while (len >= 68) {
        op = snappyEmitCopyUpTo64(op, offset, 64);
        len -= 64;
    }
    if (len > 64) {
        op = snappyEmitCopyUpTo64(op, offset, 60);
        len -= 60;
    }
    return snappyEmitCopyUpTo64(op, offset, len);
}

inline size_t matchLength(const uint8_t* a, const uint8_t* b, const uint8_t* bEnd) {
    size_t n = 0;
    // most matches end within the first eight bytes
    if (MMPQ_LIKELY(b + 8 <= bEnd)) {
        const uint64_t x = load<uint64_t>(a) ^ load<uint64_t>(b);
        if (x != 0) {
            return static_cast<size_t>(__builtin_ctzll(x) >> 3);
        }
        n = 8;
    }
    while (b + n + 8 <= bEnd) {
        const uint64_t x = load<uint64_t>(a + n) ^ load<uint64_t>(b + n);
        if (x != 0) {
            return n + static_cast<size_t>(__builtin_ctzll(x) >> 3);
        }
        n += 8;
    }
    while (b + n < bEnd && a[n] == b[n]) {
        n++;
    }
    return n;
}

// compresses one block of at most 64 KB
uint8_t* snappyCompressFragment(const uint8_t* in, size_t len, uint8_t* op, uint16_t* table, int tableBits) {
    const uint8_t* ip = in;
    const uint8_t* const ipEnd = in + len;
    const uint8_t* nextEmit = ip;
    const int shift = 32 - tableBits;
    const size_t kInputMargin = 15;
    if (len >= kInputMargin) {
        const uint8_t* const ipLimit = in + len - kInputMargin;
        uint32_t nextHash = snappyHash(load<uint32_t>(++ip), shift);
        for (;;) {
            uint32_t skip = 32;
            const uint8_t* nextIp = ip;
            const uint8_t* candidate;
            do {
                ip = nextIp;
                const uint32_t h = nextHash;
                // the step grows with every miss, incompressible data is skipped quickly
                const uint32_t step = skip >> 5;
                skip += step;
                nextIp = ip + step;
                if (nextIp > ipLimit) {
                    goto emitRemainder;
                }
                nextHash = snappyHash(load<uint32_t>(nextIp), shift);
                candidate = in + table[h];
                table[h] = static_cast<uint16_t>(ip - in);
            } while (load<uint32_t>(ip) != load<uint32_t>(candidate));

            {
                const size_t litLen = static_cast<size_t>(ip - nextEmit);
                if (litLen <= 16 && static_cast<size_t>(ipEnd - nextEmit) >= 16) {
                    // short literal: one tag byte and an unconditional 16 byte copy
                    *op++ = static_cast<uint8_t>((litLen - 1) << 2);
                    memcpy(op, nextEmit, 16);
                    op += litLen;
                } else {
                    op = snappyEmitLiteral(op, nextEmit, litLen);
                }
            }
            do {
                const uint8_t* base = ip;
                const size_t matched = 4 + matchLength(candidate + 4, ip + 4, ipEnd);
                ip += matched;
                op = snappyEmitCopy(op, static_cast<size_t>(base - candidate), matched);
                nextEmit = ip;
                if (ip >= ipLimit) {
                    goto emitRemainder;
                }
                // one load covers the hashes of ip - 1, ip and ip + 1 (ip + 7 <= end by the input margin)
                const uint64_t x = load<uint64_t>(ip - 1);
                table[snappyHash(static_cast<uint32_t>(x), shift)] = static_cast<uint16_t>(ip - in - 1);
                const uint32_t cur = static_cast<uint32_t>(x >> 8);
                const uint32_t h = snappyHash(cur, shift);
                candidate = in + table[h];
                table[h] = static_cast<uint16_t>(ip - in);
                if (cur != load<uint32_t>(candidate)) {
                    nextHash = snappyHash(static_cast<uint32_t>(x >> 16), shift);
                    ++ip;
                    break;
                }
            } while (true);
        }
    }
emitRemainder:
    if (nextEmit < ipEnd) {
        op = snappyEmitLiteral(op, nextEmit, static_cast<size_t>(ipEnd - nextEmit));
    }
    return op;
}
} // namespace

size_t snappyCompress(const uint8_t* in, size_t n, uint8_t* out) {
    uint8_t* op = putVarint(out, n);
    uint16_t table[1 << 14];
    const size_t kBlock = 65536;
    while (n > 0) {
        const size_t len = n < kBlock ? n : kBlock;
        int bits = 8;
        while (bits < 14 && (static_cast<size_t>(1) << bits) < len) {
            bits++;
        }
        memset(table, 0, sizeof(uint16_t) << bits);
        op = snappyCompressFragment(in, len, op, table, bits);
        in += len;
        n -= len;
    }
    return static_cast<size_t>(op - out);
}

bool snappyUncompressedLength(const uint8_t* in, size_t n, size_t& len) {
    ThriftIn r(in, n);
    len = static_cast<size_t>(r.varint());
    return r.err == false;
}

bool snappyUncompress(const uint8_t* in, size_t n, uint8_t* out, size_t outLen) {
    ThriftIn r(in, n);
    const uint64_t expected = r.varint();
    if (r.err || expected != outLen) {
        return false;
    }
    const uint8_t* ip = r.p;
    const uint8_t* const ipEnd = in + n;
    uint8_t* op = out;
    uint8_t* const opEnd = out + outLen;
    while (ip < ipEnd) {
        const uint8_t tag = *ip++;
        size_t len, offset;
        switch (tag & 3) {
            case 0: {
                len = static_cast<size_t>(tag >> 2) + 1;
                if (len > 60) {
                    const size_t extra = len - 60;
                    if (static_cast<size_t>(ipEnd - ip) < extra) {
                        return false;
                    }
                    uint32_t v = 0;
                    memcpy(&v, ip, extra);
                    ip += extra;
                    len = static_cast<size_t>(v) + 1;
                }
                if (static_cast<size_t>(ipEnd - ip) < len || static_cast<size_t>(opEnd - op) < len) {
                    return false;
                }
                memcpy(op, ip, len);
                ip += len;
                op += len;
                continue;
            }
            case 1:
                if (ip >= ipEnd) {
                    return false;
                }
                len = 4 + ((tag >> 2) & 7);
                offset = (static_cast<size_t>(tag >> 5) << 8) | *ip++;
                break;
            case 2:
                if (ipEnd - ip < 2) {
                    return false;
                }
                len = static_cast<size_t>(tag >> 2) + 1;
                offset = load<uint16_t>(ip);
                ip += 2;
                break;
            default:
                if (ipEnd - ip < 4) {
                    return false;
                }
                len = static_cast<size_t>(tag >> 2) + 1;
                offset = load<uint32_t>(ip);
                ip += 4;
                break;
        }
        if (offset == 0 || offset > static_cast<size_t>(op - out) || len > static_cast<size_t>(opEnd - op)) {
            return false;
        }
        const uint8_t* src = op - offset;
        if (offset >= 8 && static_cast<size_t>(opEnd - op) >= len + 8) {
            // 8 bytes at a time, may write up to 7 bytes past the copy (inside the output buffer)
            uint8_t* d = op;
            const uint8_t* const dEnd = op + len;
            while (d < dEnd) {
                store<uint64_t>(d, load<uint64_t>(src));
                d += 8;
                src += 8;
            }
        } else {
            for (size_t i = 0; i < len; i++) {
                op[i] = src[i];
            }
        }
        op += len;
    }
    return op == opEnd;
}

// ---------------------------------------------------------------------------------------------
// Writer
// ---------------------------------------------------------------------------------------------
namespace detail {
// background writer: at most one row group is in flight
struct AsyncIo {
    std::thread thread;
    std::mutex mutex;
    std::condition_variable cv;
    bool hasJob;
    bool stop;
    std::vector<Run> runs;
    uint64_t offset; // file position of the runs
    std::vector<Segment> segments;
    std::string aux;
    std::string error;
    AsyncIo() : hasJob(false), stop(false), offset(0) {}
};
} // namespace detail

namespace {
const size_t PAGE_HEADER_RESERVE = 48;
const size_t STREAM_FLUSH_BYTES = 512 * 1024;
const size_t DIRECT_STRING_MIN = 256 * 1024;

void outOfMemory() {
    fprintf(stderr, "mmparquet: out of memory\n");
    abort();
}

uint8_t* segmentAlloc(size_t size) {
    uint8_t* p = static_cast<uint8_t*>(malloc(size));
    if (p == NULL) {
        outOfMemory();
    }
    return p;
}

void segmentFree(detail::Segment& s) {
    free(s.data);
    s.data = NULL;
}

inline uint64_t columnRows(const detail::Column& c) {
    return c.chunkValues + (c.width > 0 ? c.pos / c.width : c.nvals);
}
} // namespace

Writer::Writer()
    : fd_(-1), filePos_(0), rowGroupFull_(false), rowGroupBytes_(0), totalRows_(0), numRowGroups_(0),
      streamCol_(-1), streamPos_(0), streamPending_(0), segmentSize_(0), io_(NULL), zstd_(NULL) {}

Writer::~Writer() {
    if (fd_ >= 0) {
        close();
    }
    releaseColumns();
    if (zstd_ != NULL) {
        ZSTD_freeCCtx(static_cast<ZSTD_CCtx*>(zstd_));
    }
}

void Writer::releaseColumns() {
    for (size_t i = 0; i < cols_.size(); i++) {
        detail::Column& c = cols_[i];
        free(c.own);
        free(c.bloomBits);
        for (size_t s = 0; s < c.segments.size(); s++) {
            segmentFree(c.segments[s]);
        }
    }
    cols_.clear();
    for (size_t s = 0; s < pool_.size(); s++) {
        segmentFree(pool_[s]);
    }
    pool_.clear();
}

void Writer::fail(const std::string& message) {
    if (error_.empty()) {
        error_ = message;
    }
}

detail::Segment Writer::takeSegment(size_t minCapacity) {
    detail::Segment s;
    s.size = 0;
    if (minCapacity <= segmentSize_) {
        if (io_ != NULL) {
            std::lock_guard<std::mutex> lock(io_->mutex);
            if (!pool_.empty()) {
                s = pool_.back();
                pool_.pop_back();
                s.size = 0;
                return s;
            }
        } else if (!pool_.empty()) {
            s = pool_.back();
            pool_.pop_back();
            s.size = 0;
            return s;
        }
        s.capacity = segmentSize_;
    } else {
        s.capacity = (minCapacity + 65535) & ~static_cast<size_t>(65535);
    }
    s.data = segmentAlloc(s.capacity);
    return s;
}

// callers hold the io mutex if the background writer exists
void Writer::recycleSegments(std::vector<detail::Segment>& segments) {
    for (size_t i = 0; i < segments.size(); i++) {
        if (segments[i].capacity == segmentSize_) {
            pool_.push_back(segments[i]);
        } else {
            segmentFree(segments[i]);
        }
    }
    segments.clear();
}

bool Writer::open(const std::string& path, const std::vector<ColumnSpec>& columns, const WriterOptions& options) {
    if (fd_ >= 0) {
        fail("writer is already open");
        return false;
    }
    error_.clear();
    releaseColumns();
    options_ = options;
    if (columns.empty()) {
        fail("a parquet file needs at least one column");
        return false;
    }
    if (options_.pageSize < 1024) {
        options_.pageSize = 1024;
    }
    if (options_.pageSize > (static_cast<size_t>(1) << 30)) {
        options_.pageSize = static_cast<size_t>(1) << 30;
    }
    if (options_.maxStatisticsSize < 8) {
        options_.maxStatisticsSize = 8;
    }
    if (options_.compression == COMPRESSION_ZSTD && zstd_ == NULL) {
        zstd_ = ZSTD_createCCtx();
        if (zstd_ == NULL) {
            fail("could not create the zstd context");
            return false;
        }
        // the level is a sticky parameter of the context, set once for all pages
        ZSTD_CCtx_setParameter(static_cast<ZSTD_CCtx*>(zstd_), ZSTD_c_compressionLevel, options_.compressionLevel);
    }
    segmentSize_ = (std::max<size_t>(1024 * 1024, options_.pageSize + 4096) + 65535) & ~static_cast<size_t>(65535);
    // bloom filter size: power of two number of 32 byte blocks
    size_t bloomBytes = 32;
    while (bloomBytes * 2 <= options_.bloomFilterMaxBytes && bloomBytes < (static_cast<size_t>(1) << 27)) {
        bloomBytes *= 2;
    }

    cols_.resize(columns.size());
    for (size_t i = 0; i < columns.size(); i++) {
        detail::Column& c = cols_[i];
        const ColumnSpec& spec = columns[i];
        c.name = spec.name;
        c.type = spec.type;
        c.physical = physicalType(spec.type);
        c.width = typeWidth(spec.type);
        c.encoding = spec.encoding;
        if (c.physical == PT_FLOAT || c.physical == PT_DOUBLE) {
            c.encoding = ENCODING_PLAIN;
        }
        c.statistics = spec.statistics && spec.type != TYPE_UINT32; // min/max are signed
        c.bloom = spec.bloomFilter;
        c.direct = options_.compression == COMPRESSION_NONE && c.encoding == ENCODING_PLAIN;
        if (c.width > 0) {
            size_t rows = options_.pageSize / c.width;
            if (options_.maxRowsPerPage > 0 && options_.maxRowsPerPage < rows) {
                rows = options_.maxRowsPerPage;
            }
            if (rows == 0) {
                rows = 1;
            }
            c.cap = rows * c.width;
            c.maxVals = 0;
        } else {
            c.cap = std::min<size_t>(options_.pageSize, 64 * 1024);
            c.maxVals = options_.maxRowsPerPage > 0 && options_.maxRowsPerPage < 0x7FFFFFFFU
                            ? static_cast<uint32_t>(options_.maxRowsPerPage) : 0x7FFFFFFFU;
        }
        if (c.direct) {
            beginDirectPage(c, 0);
        } else {
            c.own = static_cast<uint8_t*>(malloc(c.cap + 8));
            c.buf = c.own;
            if (c.own == NULL) {
                fail("out of memory");
                return false;
            }
        }
        if (c.bloom) {
            c.bloomBytes = bloomBytes;
            c.bloomBits = static_cast<uint32_t*>(calloc(bloomBytes / 4, 4));
            if (c.bloomBits == NULL) {
                fail("out of memory");
                return false;
            }
        }
    }

    fd_ = ::open(path.c_str(), O_WRONLY | O_CREAT | O_TRUNC, 0644);
    if (fd_ < 0) {
        fail("could not open " + path + " for writing: " + strerror(errno));
        return false;
    }
    filePos_ = 0;
    rowGroupFull_ = false;
    rowGroupBytes_ = 0;
    totalRows_ = 0;
    numRowGroups_ = 0;
    rowGroupMeta_.clear();
    metadata_.clear();
    if (!writeAll("PAR1", 4)) {
        return false;
    }
    // Column streamed in the first row group: the last string column, else the first PLAIN column
    // of the widest type. Later row groups stream the column that was largest in the row group before.
    streamCol_ = -1;
    if (options_.streamLargestColumn && !options_.asyncWrite && cols_.size() > 1) {
        uint32_t best = 0;
        for (size_t i = 0; i < cols_.size(); i++) {
            const uint32_t score = cols_[i].width == 0 ? 1000 + static_cast<uint32_t>(i)
                                                      : cols_[i].width * 2 + (cols_[i].encoding == ENCODING_PLAIN ? 1 : 0);
            if (score > best) {
                best = score;
                streamCol_ = static_cast<int>(i);
            }
        }
    }
    streamPos_ = filePos_;
    streamPending_ = 0;
    return true;
}

bool Writer::writeAll(const void* data, size_t len) {
    const char* p = static_cast<const char*>(data);
    size_t left = len;
    while (left > 0) {
        const ssize_t w = ::pwrite(fd_, p, left, static_cast<off_t>(filePos_ + (len - left)));
        if (w < 0) {
            if (errno == EINTR) {
                continue;
            }
            fail(std::string("write failed: ") + strerror(errno));
            return false;
        }
        p += w;
        left -= static_cast<size_t>(w);
    }
    filePos_ += len;
    return true;
}

namespace {
// gather write of all runs, returns an error message or an empty string
std::string writeRunsTo(int fd, const std::vector<detail::Run>& runs, uint64_t offset) {
    const size_t kMaxIov = 512;
    struct iovec iov[kMaxIov];
    size_t i = 0;
    size_t skip = 0; // bytes of runs[i] that are already written
    while (i < runs.size()) {
        size_t n = 0;
        for (size_t k = i; k < runs.size() && n < kMaxIov; k++, n++) {
            iov[n].iov_base = const_cast<uint8_t*>(runs[k].data) + (k == i ? skip : 0);
            iov[n].iov_len = runs[k].size - (k == i ? skip : 0);
        }
        ssize_t w = ::pwritev(fd, iov, static_cast<int>(n), static_cast<off_t>(offset));
        if (w < 0) {
            if (errno == EINTR) {
                continue;
            }
            return std::string("write failed: ") + strerror(errno);
        }
        size_t done = static_cast<size_t>(w);
        offset += done;
        while (i < runs.size() && done >= runs[i].size - skip) {
            done -= runs[i].size - skip;
            skip = 0;
            i++;
        }
        skip += done;
    }
    return std::string();
}
} // namespace

bool Writer::writeRuns(const std::vector<detail::Run>& runs, uint64_t offset) {
    const std::string err = writeRunsTo(fd_, runs, offset);
    if (!err.empty()) {
        fail(err);
        return false;
    }
    return true;
}

void Writer::ioLoop() {
    detail::AsyncIo& io = *io_;
    std::unique_lock<std::mutex> lock(io.mutex);
    for (;;) {
        while (!io.hasJob && !io.stop) {
            io.cv.wait(lock);
        }
        if (!io.hasJob) {
            return;
        }
        lock.unlock();
        std::string err;
        if (io.error.empty()) {
            err = writeRunsTo(fd_, io.runs, io.offset);
        }
        lock.lock();
        if (!err.empty() && io.error.empty()) {
            io.error = err;
        }
        recycleSegments(io.segments);
        io.runs.clear();
        std::string().swap(io.aux);
        io.hasJob = false;
        io.cv.notify_all();
    }
}

// waits until the background writer is idle, returns false if a write failed
bool Writer::waitForIo() {
    if (io_ == NULL) {
        return error_.empty();
    }
    std::unique_lock<std::mutex> lock(io_->mutex);
    while (io_->hasJob) {
        io_->cv.wait(lock);
    }
    if (!io_->error.empty()) {
        fail(io_->error);
    }
    return error_.empty();
}

void Writer::setMetadata(const std::string& key, const std::string& value) {
    for (size_t i = 0; i < metadata_.size(); i++) {
        if (metadata_[i].first == key) {
            metadata_[i].second = value;
            return;
        }
    }
    metadata_.push_back(std::make_pair(key, value));
}

uint64_t Writer::rowsWritten() const {
    if (cols_.empty()) {
        return totalRows_;
    }
    return totalRows_ + columnRows(cols_[0]);
}

void Writer::writeFixed(size_t column, const void* values, size_t n, size_t width) {
    detail::Column& col = cols_[column];
    if (column == 0 && rowGroupFull_) {
        cutRowGroup();
    }
    const uint8_t* src = static_cast<const uint8_t*>(values);
    size_t left = n * width;
    while (left > 0) {
        if (!col.direct && col.pos == 0 && left >= col.cap) {
            // full pages are encoded straight from the caller's memory
            emitPage(col, src, col.cap, col.cap / width);
            src += col.cap;
            left -= col.cap;
            continue;
        }
        const size_t take = std::min(left, col.cap - col.pos);
        memcpy(col.buf + col.pos, src, take);
        col.pos += take;
        src += take;
        left -= take;
        if (col.pos >= col.cap) {
            flushPage(col);
        }
    }
}

void Writer::writeStrings(size_t column, const char* data, const uint64_t* offsets, size_t n) {
    if (column == 0 && rowGroupFull_) {
        cutRowGroup();
    }
    detail::Column& col = cols_[column];
    for (size_t i = 0; i < n; i++) {
        const size_t len = static_cast<size_t>(offsets[i + 1] - offsets[i]);
        if (MMPQ_UNLIKELY(col.pos + 4 + len > col.cap)) {
            makeStringRoom(col, len);
        }
        const uint32_t l = static_cast<uint32_t>(len);
        memcpy(col.buf + col.pos, &l, 4);
        memcpy(col.buf + col.pos + 4, data + offsets[i], len);
        col.pos += 4 + len;
        if (++col.nvals >= col.maxVals) {
            flushPage(col);
        }
    }
}

// Points the page buffer of a direct column behind the data of its last segment, leaving room
// for the page header in front of it.
void Writer::beginDirectPage(detail::Column& col, size_t minBody) {
    size_t want;
    if (col.width > 0) {
        want = col.cap;
    } else {
        want = std::max(minBody, std::min(options_.pageSize, DIRECT_STRING_MIN));
    }
    const size_t need = PAGE_HEADER_RESERVE + want + 8;
    if (col.segments.empty() || col.segments.back().capacity - col.segments.back().size < need) {
        col.segments.push_back(takeSegment(need));
    }
    detail::Segment& s = col.segments.back();
    col.buf = s.data + s.size + PAGE_HEADER_RESERVE;
    if (col.width == 0) {
        const size_t avail = s.capacity - s.size - PAGE_HEADER_RESERVE - 8;
        col.cap = std::min(std::max(options_.pageSize, minBody), avail);
    }
    col.pos = 0;
    col.nvals = 0;
}

void Writer::makeStringRoom(detail::Column& col, size_t len) {
    if (len > 0x7FF00000U) {
        fail("string values are limited to 2 GB");
    }
    const size_t need = 4 + len;
    if (col.direct) {
        // the page ends where the segment ends
        if (col.nvals > 0) {
            flushPage(col);
        }
        if (need > col.cap) {
            beginDirectPage(col, need);
        }
        return;
    }
    if (col.nvals > 0 && col.pos + need > options_.pageSize) {
        flushPage(col);
    }
    if (col.pos + need > col.cap) {
        // the buffer grows up to the page size, and beyond it only for a single huge value
        size_t newCap = col.cap;
        while (newCap < col.pos + need && newCap < options_.pageSize) {
            newCap *= 2;
        }
        newCap = std::min(newCap, options_.pageSize);
        if (newCap < col.pos + need) {
            newCap = col.pos + need;
        }
        uint8_t* nb = static_cast<uint8_t*>(realloc(col.own, newCap + 8));
        if (nb == NULL) {
            outOfMemory();
        }
        col.own = nb;
        col.buf = nb;
        col.cap = newCap;
    }
}

void Writer::appendToChunk(detail::Column& col, const uint8_t* data, size_t len) {
    while (len > 0) {
        if (col.segments.empty() || col.segments.back().size == col.segments.back().capacity) {
            col.segments.push_back(takeSegment(0));
        }
        detail::Segment& s = col.segments.back();
        const size_t take = std::min(len, s.capacity - s.size);
        uint8_t* dst = s.data + s.size;
        memcpy(dst, data, take);
        s.size += take;
        if (!col.runs.empty() && col.runs.back().data + col.runs.back().size == dst) {
            col.runs.back().size += take;
        } else {
            detail::Run r = {dst, take};
            col.runs.push_back(r);
        }
        data += take;
        len -= take;
    }
}

// Writes the finished pages of the streamed column to the file and reuses its buffer.
void Writer::flushStream(detail::Column& col) {
    if (col.runs.empty()) {
        return;
    }
    writeRuns(col.runs, streamPos_);
    streamPos_ += streamPending_;
    streamPending_ = 0;
    col.runs.clear();
    if (col.segments.size() > 1) {
        std::vector<detail::Segment> rest(col.segments.begin(), col.segments.end() - 1);
        col.segments.erase(col.segments.begin(), col.segments.end() - 1);
        recycleSegments(rest);
    }
    col.segments.back().size = 0;
    if (col.direct) {
        beginDirectPage(col, 0);
    }
}

void Writer::flushPage(detail::Column& col) {
    const size_t n = col.width > 0 ? col.pos / col.width : col.nvals;
    if (n == 0) {
        return;
    }
    emitPage(col, col.buf, col.pos, n);
    if (!col.direct) {
        col.pos = 0;
        col.nvals = 0;
        if (col.width == 0 && col.cap > 2 * options_.pageSize) {
            // a page with a huge value: release the oversized buffer
            free(col.own);
            col.cap = options_.pageSize;
            col.own = static_cast<uint8_t*>(malloc(col.cap + 8));
            if (col.own == NULL) {
                outOfMemory();
            }
            col.buf = col.own;
        }
    }
}

// Encodes, compresses and stores one data page. values holds n PLAIN encoded values in bytes bytes.
void Writer::emitPage(detail::Column& col, const uint8_t* values, size_t bytes, size_t n) {
    if (!error_.empty()) {
        if (col.direct) {
            col.pos = 0;
            col.nvals = 0;
        }
        return;
    }
    const uint8_t* body = values;
    size_t bodyLen = bytes;

    // statistics
    detail::PageInfo page;
    page.minPos = page.minLen = page.maxPos = page.maxLen = 0;
    if (col.statistics) {
        if (col.width > 0) {
            uint64_t mnBits = 0, mxBits = 0;
            bool valid = true;
            switch (col.physical) {
                case PT_INT32: {
                    int32_t mn = std::numeric_limits<int32_t>::max(), mx = std::numeric_limits<int32_t>::min();
                    kernels->minMaxI32(values, n, mn, mx);
                    mnBits = static_cast<uint32_t>(mn);
                    mxBits = static_cast<uint32_t>(mx);
                    break;
                }
                case PT_INT64: {
                    int64_t mn = std::numeric_limits<int64_t>::max(), mx = std::numeric_limits<int64_t>::min();
                    kernels->minMaxI64(values, n, mn, mx);
                    mnBits = static_cast<uint64_t>(mn);
                    mxBits = static_cast<uint64_t>(mx);
                    break;
                }
                case PT_FLOAT: {
                    float mn = 0, mx = 0;
                    valid = floatMinMax<float>(kernels->minMaxF32, values, n, mn, mx);
                    uint32_t a, b;
                    memcpy(&a, &mn, 4);
                    memcpy(&b, &mx, 4);
                    mnBits = a;
                    mxBits = b;
                    break;
                }
                default: {
                    double mn = 0, mx = 0;
                    valid = floatMinMax<double>(kernels->minMaxF64, values, n, mn, mx);
                    memcpy(&mnBits, &mn, 8);
                    memcpy(&mxBits, &mx, 8);
                    break;
                }
            }
            if (valid) {
                page.minPos = static_cast<uint32_t>(col.pageStats.size());
                page.minLen = col.width;
                col.pageStats.append(reinterpret_cast<const char*>(&mnBits), col.width);
                page.maxPos = static_cast<uint32_t>(col.pageStats.size());
                page.maxLen = col.width;
                col.pageStats.append(reinterpret_cast<const char*>(&mxBits), col.width);
                if (!col.hasMinMax) {
                    col.minBits = mnBits;
                    col.maxBits = mxBits;
                    col.hasMinMax = true;
                } else {
                    if (fixedLess(col.physical, mnBits, col.minBits)) {
                        col.minBits = mnBits;
                    }
                    if (fixedLess(col.physical, col.maxBits, mxBits)) {
                        col.maxBits = mxBits;
                    }
                }
            }
            // a page of NaN values has no min/max: minLen stays 0 and the chunk gets no column index
        } else {
            // most comparisons are decided by the 16 byte prefix keys, without comparing the strings
            // (identifiers of one column usually share their first bytes, 8 byte keys decide little)
            const uint8_t* p = values;
            const uint8_t* mn = p + 4;
            size_t mnLen = load<uint32_t>(p);
            const uint8_t* mx = mn;
            size_t mxLen = mnLen;
            PrefixKey16 mnKey = prefixKey16(mn, mnLen);
            PrefixKey16 mxKey = mnKey;
            p += 4 + mnLen;
            for (size_t i = 1; i < n; i++) {
                const size_t len = load<uint32_t>(p);
                const uint8_t* s = p + 4;
                const PrefixKey16 key = prefixKey16(s, len);
                if (keyLess(key, mnKey)) {
                    mn = s;
                    mnLen = len;
                    mnKey = key;
                } else if (keyLess(mxKey, key)) {
                    mx = s;
                    mxLen = len;
                    mxKey = key;
                } else if (keyEqual(key, mxKey)) {
                    // repeated values of a sorted column end up here: equal if short and of equal length
                    if (!(len == mxLen && len <= 16) && bytesLess(mx, mxLen, s, len)) {
                        mx = s;
                        mxLen = len;
                    } else if (keyEqual(key, mnKey) && !(len == mnLen && len <= 16) && bytesLess(s, len, mn, mnLen)) {
                        mn = s;
                        mnLen = len;
                    }
                } else if (keyEqual(key, mnKey)) {
                    if (!(len == mnLen && len <= 16) && bytesLess(s, len, mn, mnLen)) {
                        mn = s;
                        mnLen = len;
                    }
                }
                p += 4 + len;
            }
            if (!col.hasMinMax) {
                col.minStr.assign(reinterpret_cast<const char*>(mn), mnLen);
                col.maxStr.assign(reinterpret_cast<const char*>(mx), mxLen);
                col.hasMinMax = true;
            } else {
                if (bytesLess(mn, mnLen, reinterpret_cast<const uint8_t*>(col.minStr.data()), col.minStr.size())) {
                    col.minStr.assign(reinterpret_cast<const char*>(mn), mnLen);
                }
                if (bytesLess(reinterpret_cast<const uint8_t*>(col.maxStr.data()), col.maxStr.size(), mx, mxLen)) {
                    col.maxStr.assign(reinterpret_cast<const char*>(mx), mxLen);
                }
            }
            const size_t tmin = truncatedMinLength(mn, mnLen, options_.maxStatisticsSize);
            page.minPos = static_cast<uint32_t>(col.pageStats.size());
            page.minLen = static_cast<uint32_t>(tmin);
            col.pageStats.append(reinterpret_cast<const char*>(mn), tmin);
            std::string tmax;
            truncatedMax(mx, mxLen, options_.maxStatisticsSize, tmax);
            page.maxPos = static_cast<uint32_t>(col.pageStats.size());
            page.maxLen = static_cast<uint32_t>(tmax.size());
            col.pageStats.append(tmax);
        }
    }

    // bloom filter: the hashes of a page are collected in batches (repeated values are skipped)
    if (col.bloom) {
        const size_t blocks = col.bloomBytes / 32;
        uint32_t* bits = col.bloomBits;
        const size_t kBatch = 256;
        uint64_t hashes[kBatch];
        size_t pending = 0;
        if (col.width == 8) {
            uint64_t last = col.bloomLast;
            bool hasLast = col.bloomHasLast;
            for (size_t i = 0; i < n; i++) {
                const uint64_t v = load<uint64_t>(values + i * 8);
                if (hasLast && v == last) {
                    continue;
                }
                last = v;
                hasLast = true;
                hashes[pending++] = xxhash64of8(v);
                if (pending == kBatch) {
                    kernels->bloomAdd(bits, blocks, hashes, pending);
                    pending = 0;
                }
            }
            col.bloomLast = last;
            col.bloomHasLast = hasLast;
        } else if (col.width == 4) {
            uint32_t last = static_cast<uint32_t>(col.bloomLast);
            bool hasLast = col.bloomHasLast;
            for (size_t i = 0; i < n; i++) {
                const uint32_t v = load<uint32_t>(values + i * 4);
                if (hasLast && v == last) {
                    continue;
                }
                last = v;
                hasLast = true;
                hashes[pending++] = xxhash64of4(v);
                if (pending == kBatch) {
                    kernels->bloomAdd(bits, blocks, hashes, pending);
                    pending = 0;
                }
            }
            col.bloomLast = last;
            col.bloomHasLast = hasLast;
        } else {
            const uint8_t* p = values;
            const uint8_t* prev = NULL;
            size_t prevLen = 0;
            for (size_t i = 0; i < n; i++) {
                const size_t len = load<uint32_t>(p);
                const uint8_t* s = p + 4;
                // consecutive equal values (sorted key columns) are hashed once; most different
                // values are told apart by their first 8 bytes without a call to memcmp
                if (prev == NULL || len != prevLen || (len >= 8 && load<uint64_t>(prev) != load<uint64_t>(s))
                    || memcmp(prev, s, len) != 0) {
                    hashes[pending++] = xxhash64Inline(s, len);
                    if (pending == kBatch) {
                        kernels->bloomAdd(bits, blocks, hashes, pending);
                        pending = 0;
                    }
                }
                prev = s;
                prevLen = len;
                p += 4 + len;
            }
        }
        if (pending > 0) {
            kernels->bloomAdd(bits, blocks, hashes, pending);
        }
    }

    // encoding
    int encoding = ENC_PLAIN;
    if (col.encoding == ENCODING_DELTA) {
        if (col.physical == PT_INT32 || col.physical == PT_INT64) {
            encoding = ENC_DELTA_BINARY_PACKED;
            const size_t bound = deltaEncodeBound(n, col.width);
            if (encodeBuf_.size() < bound) {
                encodeBuf_.resize(bound);
            }
            bodyLen = col.physical == PT_INT32 ? deltaEncode<int32_t, uint32_t>(values, n, encodeBuf_.data())
                                               : deltaEncode<int64_t, uint64_t>(values, n, encodeBuf_.data());
            body = encodeBuf_.data();
        } else if (col.physical == PT_BYTE_ARRAY) {
            encoding = ENC_DELTA_LENGTH_BYTE_ARRAY;
            const size_t lenBytes = n * 4;
            const size_t bound = lenBytes + deltaEncodeBound(n, 4) + bytes;
            if (encodeBuf_.size() < bound) {
                encodeBuf_.resize(bound);
            }
            // the lengths are collected at the end of the buffer, the encoded page starts at the front
            uint8_t* lens = encodeBuf_.data() + bound - lenBytes;
            const uint8_t* p = values;
            for (size_t i = 0; i < n; i++) {
                const uint32_t len = load<uint32_t>(p);
                store<uint32_t>(lens + i * 4, len);
                p += 4 + len;
            }
            const size_t out = deltaEncode<int32_t, uint32_t>(lens, n, encodeBuf_.data());
            p = values;
            uint8_t* dst = encodeBuf_.data() + out;
            for (size_t i = 0; i < n; i++) {
                const uint32_t len = load<uint32_t>(p);
                memcpy(dst, p + 4, len);
                dst += len;
                p += 4 + len;
            }
            bodyLen = static_cast<size_t>(dst - encodeBuf_.data());
            body = encodeBuf_.data();
        }
    }
    if (bodyLen > 0x7FFFFFF0U) {
        fail("page too large");
        if (col.direct) {
            col.pos = 0;
            col.nvals = 0;
        }
        return;
    }

    // compression
    const uint8_t* comp = body;
    size_t compLen = bodyLen;
    if (options_.compression == COMPRESSION_SNAPPY) {
        const size_t bound = snappyMaxCompressedLength(bodyLen);
        if (compressBuf_.size() < bound) {
            compressBuf_.resize(bound);
        }
        compLen = snappyCompress(body, bodyLen, compressBuf_.data());
        comp = compressBuf_.data();
    } else if (options_.compression == COMPRESSION_ZSTD) {
        const size_t bound = ZSTD_compressBound(bodyLen);
        if (compressBuf_.size() < bound) {
            compressBuf_.resize(bound);
        }
        compLen = ZSTD_compress2(static_cast<ZSTD_CCtx*>(zstd_), compressBuf_.data(), bound, body, bodyLen);
        if (ZSTD_isError(compLen)) {
            fail(std::string("zstd compression failed: ") + ZSTD_getErrorName(compLen));
            return;
        }
        comp = compressBuf_.data();
    } else if (options_.compression == COMPRESSION_GZIP) {
#ifdef HAVE_ZLIB
        // one gzip member per page
        z_stream zs;
        memset(&zs, 0, sizeof(zs));
        const int level = std::min(9, std::max(1, options_.compressionLevel));
        if (deflateInit2(&zs, level, Z_DEFLATED, 15 + 16, 8, Z_DEFAULT_STRATEGY) != Z_OK) {
            fail("gzip compression failed");
            return;
        }
        const size_t bound = deflateBound(&zs, bodyLen);
        if (compressBuf_.size() < bound) {
            compressBuf_.resize(bound);
        }
        zs.next_in = const_cast<Bytef*>(body);
        zs.avail_in = static_cast<uInt>(bodyLen);
        zs.next_out = compressBuf_.data();
        zs.avail_out = static_cast<uInt>(bound);
        const int r = deflate(&zs, Z_FINISH);
        compLen = zs.total_out;
        deflateEnd(&zs);
        if (r != Z_STREAM_END) {
            fail("gzip compression failed");
            return;
        }
        comp = compressBuf_.data();
#else
        fail("gzip compression is not available (built without zlib)");
        return;
#endif
    }

    // page header
    uint8_t header[PAGE_HEADER_RESERVE];
    uint8_t* h = header;
    *h++ = 0x15; // 1: type (i32)
    h = putVarint(h, zigzag(PAGE_DATA));
    *h++ = 0x15; // 2: uncompressed_page_size
    h = putVarint(h, zigzag(static_cast<int64_t>(bodyLen)));
    *h++ = 0x15; // 3: compressed_page_size
    h = putVarint(h, zigzag(static_cast<int64_t>(compLen)));
    if (options_.pageChecksum) {
        *h++ = 0x15; // 4: crc
        h = putVarint(h, zigzag(static_cast<int32_t>(crc32(comp, compLen))));
        *h++ = 0x1C; // 5: data_page_header (struct)
    } else {
        *h++ = 0x2C;
    }
    *h++ = 0x15; // 1: num_values
    h = putVarint(h, zigzag(static_cast<int64_t>(n)));
    *h++ = 0x15; // 2: encoding
    h = putVarint(h, zigzag(encoding));
    *h++ = 0x15; // 3: definition_level_encoding
    h = putVarint(h, zigzag(ENC_RLE));
    *h++ = 0x15; // 4: repetition_level_encoding
    h = putVarint(h, zigzag(ENC_RLE));
    *h++ = 0; // end of data_page_header
    *h++ = 0; // end of page header
    const size_t headerLen = static_cast<size_t>(h - header);

    page.offset = col.chunkBytes;
    page.size = static_cast<uint32_t>(headerLen + compLen);
    page.firstRow = col.chunkValues;
    col.pages.push_back(page);
    if (col.direct) {
        // the page body already sits in the segment: put the header right in front of it
        uint8_t* start = col.buf - headerLen;
        memcpy(start, header, headerLen);
        detail::Run r = {start, headerLen + compLen};
        col.runs.push_back(r);
        detail::Segment& s = col.segments.back();
        s.size = static_cast<size_t>(col.buf + compLen - s.data);
        beginDirectPage(col, 0);
    } else {
        appendToChunk(col, header, headerLen);
        appendToChunk(col, comp, compLen);
    }
    col.chunkBytes += headerLen + compLen;
    col.chunkUncompressed += headerLen + bodyLen;
    col.chunkValues += n;
    if (streamCol_ >= 0 && &col == &cols_[static_cast<size_t>(streamCol_)]) {
        streamPending_ += headerLen + compLen;
        if (streamPending_ >= STREAM_FLUSH_BYTES) {
            flushStream(col);
        }
    }
    // row groups are sized by their PLAIN encoded values
    rowGroupBytes_ += bytes;
    if (rowGroupBytes_ >= options_.rowGroupSize) {
        rowGroupFull_ = true;
    }
}

void Writer::cutRowGroup() {
    // only cut at a row boundary: all columns hold the same number of rows
    const uint64_t rows = columnRows(cols_[0]);
    for (size_t i = 1; i < cols_.size(); i++) {
        if (columnRows(cols_[i]) != rows) {
            return;
        }
    }
    writeRowGroup(false);
}

bool Writer::flushRowGroup() {
    if (fd_ < 0) {
        fail("writer is not open");
        return false;
    }
    return writeRowGroup(false);
}

bool Writer::writeRowGroup(bool final) {
    for (size_t i = 0; i < cols_.size(); i++) {
        flushPage(cols_[i]);
    }
    rowGroupFull_ = false;
    rowGroupBytes_ = 0;
    if (!error_.empty()) {
        return false;
    }
    const uint64_t rows = cols_[0].chunkValues;
    for (size_t i = 1; i < cols_.size(); i++) {
        if (cols_[i].chunkValues != rows) {
            fail("column " + cols_[i].name + " holds " + std::to_string(cols_[i].chunkValues) + " rows, column "
                 + cols_[0].name + " holds " + std::to_string(rows));
            return false;
        }
    }
    if (rows == 0) {
        return true;
    }

    // File layout of the row group: the streamed column chunk (already in the file), the other
    // column chunks, bloom filters, column indexes, offset indexes.
    const uint64_t rowGroupStart = filePos_;
    const size_t streamed = streamCol_ >= 0 ? static_cast<size_t>(streamCol_) : cols_.size();
    std::vector<uint64_t> chunkOffset(cols_.size());
    uint64_t totalCompressed = 0, totalUncompressed = 0;
    uint64_t pos = filePos_;
    if (streamed < cols_.size()) {
        flushStream(cols_[streamed]);
        if (!error_.empty()) {
            return false;
        }
        chunkOffset[streamed] = pos;
        pos += cols_[streamed].chunkBytes;
    }
    const uint64_t restStart = pos;
    for (size_t i = 0; i < cols_.size(); i++) {
        if (i != streamed) {
            chunkOffset[i] = pos;
            pos += cols_[i].chunkBytes;
        }
        totalCompressed += cols_[i].chunkBytes;
        totalUncompressed += cols_[i].chunkUncompressed;
    }
    const uint64_t auxStart = pos;

    std::string aux;
    std::vector<uint64_t> bloomOffset(cols_.size(), 0), bloomLength(cols_.size(), 0);
    std::vector<uint64_t> ciOffset(cols_.size(), 0), ciLength(cols_.size(), 0);
    std::vector<uint64_t> oiOffset(cols_.size(), 0), oiLength(cols_.size(), 0);
    for (size_t i = 0; i < cols_.size(); i++) {
        detail::Column& c = cols_[i];
        if (!c.bloom) {
            continue;
        }
        // Shrink the filter to the data: estimate the number of distinct values from the fill
        // ratio, then fold (OR adjacent blocks, the block index is the top bits of the hash)
        // while enough bits per value remain.
        size_t bytes = c.bloomBytes;
        size_t setBits = 0;
        for (size_t w = 0; w < bytes / 4; w++) {
            setBits += static_cast<size_t>(__builtin_popcount(c.bloomBits[w]));
        }
        const double m = static_cast<double>(bytes) * 8.0;
        const double fill = static_cast<double>(setBits) / m;
        if (fill < 0.4) {
            const double ndv = std::max(1.0, -(m / 8.0) * std::log(1.0 - fill));
            const double needBits = ndv * options_.bloomFilterBitsPerValue;
            while (bytes > 32 && static_cast<double>(bytes / 2) * 8.0 >= needBits) {
                const size_t words = bytes / 4;
                for (size_t b = 0; b < words / 16; b++) {
                    for (size_t k = 0; k < 8; k++) {
                        c.bloomBits[b * 8 + k] = c.bloomBits[b * 16 + k] | c.bloomBits[b * 16 + 8 + k];
                    }
                }
                bytes /= 2;
            }
        }
        bloomOffset[i] = auxStart + aux.size();
        ThriftOut t(aux);
        t.i32(1, static_cast<int32_t>(bytes));
        t.structBegin(2); t.structBegin(1); t.structEnd(); t.structEnd(); // algorithm: BLOCK
        t.structBegin(3); t.structBegin(1); t.structEnd(); t.structEnd(); // hash: XXHASH
        t.structBegin(4); t.structBegin(1); t.structEnd(); t.structEnd(); // compression: UNCOMPRESSED
        aux.push_back(0);
        aux.append(reinterpret_cast<const char*>(c.bloomBits), bytes);
        bloomLength[i] = auxStart + aux.size() - bloomOffset[i];
        memset(c.bloomBits, 0, c.bloomBytes);
        c.bloomHasLast = false;
    }
    if (options_.pageIndex) {
        for (size_t i = 0; i < cols_.size(); i++) {
            detail::Column& c = cols_[i];
            if (!c.statistics) {
                continue;
            }
            bool complete = true;
            for (size_t p = 0; p < c.pages.size(); p++) {
                // fixed width pages without min/max (only NaN values) have minLen 0
                if (c.width > 0 && c.pages[p].minLen == 0) {
                    complete = false;
                }
            }
            if (!complete) {
                continue;
            }
            // boundary order of fixed width columns
            int order = 0; // UNORDERED
            if (c.width > 0) {
                bool asc = true, desc = true;
                for (size_t p = 1; p < c.pages.size(); p++) {
                    uint64_t pmin = 0, pmax = 0, cmin = 0, cmax = 0;
                    memcpy(&pmin, c.pageStats.data() + c.pages[p - 1].minPos, c.width);
                    memcpy(&pmax, c.pageStats.data() + c.pages[p - 1].maxPos, c.width);
                    memcpy(&cmin, c.pageStats.data() + c.pages[p].minPos, c.width);
                    memcpy(&cmax, c.pageStats.data() + c.pages[p].maxPos, c.width);
                    if (fixedLess(c.physical, cmin, pmin) || fixedLess(c.physical, cmax, pmax)) {
                        asc = false;
                    }
                    if (fixedLess(c.physical, pmin, cmin) || fixedLess(c.physical, pmax, cmax)) {
                        desc = false;
                    }
                }
                order = asc ? 1 : (desc ? 2 : 0);
            }
            ciOffset[i] = auxStart + aux.size();
            ThriftOut t(aux);
            t.listBegin(1, T_TRUE, c.pages.size()); // null_pages
            for (size_t p = 0; p < c.pages.size(); p++) {
                t.elemBool(false);
            }
            t.listBegin(2, T_BINARY, c.pages.size()); // min_values
            for (size_t p = 0; p < c.pages.size(); p++) {
                t.elemBinary(c.pageStats.data() + c.pages[p].minPos, c.pages[p].minLen);
            }
            t.listBegin(3, T_BINARY, c.pages.size()); // max_values
            for (size_t p = 0; p < c.pages.size(); p++) {
                t.elemBinary(c.pageStats.data() + c.pages[p].maxPos, c.pages[p].maxLen);
            }
            t.i32(4, order); // boundary_order
            t.listBegin(5, T_I64, c.pages.size()); // null_counts
            for (size_t p = 0; p < c.pages.size(); p++) {
                t.elemI64(0);
            }
            aux.push_back(0);
            ciLength[i] = auxStart + aux.size() - ciOffset[i];
        }
        for (size_t i = 0; i < cols_.size(); i++) {
            detail::Column& c = cols_[i];
            oiOffset[i] = auxStart + aux.size();
            ThriftOut t(aux);
            t.listBegin(1, T_STRUCT, c.pages.size());
            for (size_t p = 0; p < c.pages.size(); p++) {
                t.push();
                t.i64(1, static_cast<int64_t>(chunkOffset[i] + c.pages[p].offset));
                t.i32(2, static_cast<int32_t>(c.pages[p].size));
                t.i64(3, static_cast<int64_t>(c.pages[p].firstRow));
                t.structEnd();
            }
            aux.push_back(0);
            oiLength[i] = auxStart + aux.size() - oiOffset[i];
        }
    }

    // RowGroup metadata
    {
        ThriftOut t(rowGroupMeta_);
        t.push();
        t.listBegin(1, T_STRUCT, cols_.size());
        for (size_t i = 0; i < cols_.size(); i++) {
            detail::Column& c = cols_[i];
            int encoding = ENC_PLAIN;
            if (c.encoding == ENCODING_DELTA) {
                encoding = c.physical == PT_BYTE_ARRAY ? ENC_DELTA_LENGTH_BYTE_ARRAY : ENC_DELTA_BINARY_PACKED;
            }
            t.push(); // ColumnChunk
            t.i64(2, 0); // file_offset (deprecated)
            t.structBegin(3); // ColumnMetaData
            t.i32(1, c.physical);
            t.listBegin(2, T_I32, 1);
            t.elemI32(encoding);
            t.listBegin(3, T_BINARY, 1);
            t.elemBinary(c.name.data(), c.name.size());
            int codec = CODEC_UNCOMPRESSED;
            if (options_.compression == COMPRESSION_SNAPPY) {
                codec = CODEC_SNAPPY;
            } else if (options_.compression == COMPRESSION_GZIP) {
                codec = CODEC_GZIP;
            } else if (options_.compression == COMPRESSION_ZSTD) {
                codec = CODEC_ZSTD;
            }
            t.i32(4, codec);
            t.i64(5, static_cast<int64_t>(c.chunkValues));
            t.i64(6, static_cast<int64_t>(c.chunkUncompressed));
            t.i64(7, static_cast<int64_t>(c.chunkBytes));
            t.i64(9, static_cast<int64_t>(chunkOffset[i]));
            t.structBegin(12); // Statistics
            t.i64(3, 0); // null_count
            if (c.statistics && c.hasMinMax) {
                if (c.width > 0) {
                    t.binary(5, reinterpret_cast<const char*>(&c.maxBits), c.width);
                    t.binary(6, reinterpret_cast<const char*>(&c.minBits), c.width);
                    t.boolean(7, true);
                    t.boolean(8, true);
                } else {
                    std::string tmax;
                    const bool maxTruncated = truncatedMax(reinterpret_cast<const uint8_t*>(c.maxStr.data()), c.maxStr.size(),
                                                           options_.maxStatisticsSize, tmax);
                    const size_t tmin = truncatedMinLength(reinterpret_cast<const uint8_t*>(c.minStr.data()), c.minStr.size(),
                                                           options_.maxStatisticsSize);
                    t.binary(5, tmax);
                    t.binary(6, c.minStr.data(), tmin);
                    t.boolean(7, !maxTruncated);
                    t.boolean(8, tmin == c.minStr.size());
                }
            }
            t.structEnd();
            t.listBegin(13, T_STRUCT, 1); // encoding_stats
            t.push();
            t.i32(1, PAGE_DATA);
            t.i32(2, encoding);
            t.i32(3, static_cast<int32_t>(c.pages.size()));
            t.structEnd();
            if (bloomLength[i] > 0) {
                t.i64(14, static_cast<int64_t>(bloomOffset[i]));
                t.i32(15, static_cast<int32_t>(bloomLength[i]));
            }
            t.structEnd(); // ColumnMetaData
            if (oiLength[i] > 0) {
                t.i64(4, static_cast<int64_t>(oiOffset[i]));
                t.i32(5, static_cast<int32_t>(oiLength[i]));
            }
            if (ciLength[i] > 0) {
                t.i64(6, static_cast<int64_t>(ciOffset[i]));
                t.i32(7, static_cast<int32_t>(ciLength[i]));
            }
            t.structEnd(); // ColumnChunk
        }
        t.i64(2, static_cast<int64_t>(totalUncompressed));
        t.i64(3, static_cast<int64_t>(rows));
        t.i64(5, static_cast<int64_t>(rowGroupStart));
        t.i64(6, static_cast<int64_t>(totalCompressed));
        t.i16(7, static_cast<int16_t>(numRowGroups_ & 0x7FFF));
        t.structEnd();
    }

    // write the row group, or hand it to the background writer
    std::vector<detail::Run> runs;
    for (size_t i = 0; i < cols_.size(); i++) {
        runs.insert(runs.end(), cols_[i].runs.begin(), cols_[i].runs.end());
    }
    const uint64_t rowGroupEnd = auxStart + aux.size();
    bool ok = true;
    if (options_.asyncWrite) {
        if (io_ == NULL) {
            io_ = new detail::AsyncIo();
            io_->thread = std::thread(&Writer::ioLoop, this);
        }
        ok = waitForIo();
        if (ok) {
            std::lock_guard<std::mutex> lock(io_->mutex);
            io_->runs.swap(runs);
            io_->offset = restStart;
            io_->aux.swap(aux);
            if (!io_->aux.empty()) {
                detail::Run r = {reinterpret_cast<const uint8_t*>(io_->aux.data()), io_->aux.size()};
                io_->runs.push_back(r);
            }
            for (size_t i = 0; i < cols_.size(); i++) {
                io_->segments.insert(io_->segments.end(), cols_[i].segments.begin(), cols_[i].segments.end());
                cols_[i].segments.clear();
            }
            io_->hasJob = true;
            io_->cv.notify_all();
        }
    } else if (final) {
        // last row group: no buffer is needed again, release every column as soon as it is written
        uint64_t at = restStart;
        for (size_t i = 0; i < cols_.size() && ok; i++) {
            ok = writeRuns(cols_[i].runs, at);
            if (i != streamed) {
                at += cols_[i].chunkBytes;
            }
            for (size_t k = 0; k < cols_[i].segments.size(); k++) {
                segmentFree(cols_[i].segments[k]);
            }
            cols_[i].segments.clear();
            cols_[i].runs.clear();
        }
        if (ok && !aux.empty()) {
            runs.clear();
            detail::Run r = {reinterpret_cast<const uint8_t*>(aux.data()), aux.size()};
            runs.push_back(r);
            ok = writeRuns(runs, auxStart);
        }
    } else {
        if (!aux.empty()) {
            detail::Run r = {reinterpret_cast<const uint8_t*>(aux.data()), aux.size()};
            runs.push_back(r);
        }
        ok = writeRuns(runs, restStart);
    }
    filePos_ = rowGroupEnd;
    // the next row group streams the column that was the largest one in this row group
    if (streamCol_ >= 0) {
        size_t largest = 0;
        for (size_t i = 1; i < cols_.size(); i++) {
            if (cols_[i].chunkBytes > cols_[largest].chunkBytes) {
                largest = i;
            }
        }
        streamCol_ = static_cast<int>(largest);
    }
    streamPos_ = filePos_;
    streamPending_ = 0;

    numRowGroups_++;
    totalRows_ += rows;
    for (size_t i = 0; i < cols_.size(); i++) {
        detail::Column& c = cols_[i];
        if (io_ != NULL) {
            std::lock_guard<std::mutex> lock(io_->mutex);
            recycleSegments(c.segments);
        } else {
            recycleSegments(c.segments);
        }
        c.runs.clear();
        c.chunkBytes = 0;
        c.chunkUncompressed = 0;
        c.chunkValues = 0;
        c.pages.clear();
        c.pageStats.clear();
        c.hasMinMax = false;
        c.minStr.clear();
        c.maxStr.clear();
        if (c.direct && !final) {
            beginDirectPage(c, 0);
        }
    }
    return ok;
}

bool Writer::close() {
    if (fd_ < 0) {
        fail("writer is not open");
        return false;
    }
    writeRowGroup(true);
    if (io_ != NULL) {
        waitForIo();
        {
            std::lock_guard<std::mutex> lock(io_->mutex);
            io_->stop = true;
            io_->cv.notify_all();
        }
        io_->thread.join();
        delete io_;
        io_ = NULL;
    }
    if (error_.empty()) {
        std::string footer;
        ThriftOut t(footer);
        t.i32(1, 2); // version
        t.listBegin(2, T_STRUCT, cols_.size() + 1); // schema
        t.push();
        t.binary(4, "schema", 6);
        t.i32(5, static_cast<int32_t>(cols_.size()));
        t.structEnd();
        for (size_t i = 0; i < cols_.size(); i++) {
            const detail::Column& c = cols_[i];
            t.push();
            t.i32(1, c.physical);
            t.i32(3, 0); // REQUIRED
            t.binary(4, c.name);
            int bits = 0;
            bool isSigned = true;
            switch (c.type) {
                case TYPE_STRING:
                    t.i32(6, CT_UTF8);
                    t.structBegin(10); t.structBegin(1); t.structEnd(); t.structEnd();
                    break;
                case TYPE_INT8: bits = 8; t.i32(6, CT_INT_8); break;
                case TYPE_UINT8: bits = 8; isSigned = false; t.i32(6, CT_UINT_8); break;
                case TYPE_INT16: bits = 16; t.i32(6, CT_INT_16); break;
                case TYPE_UINT32: bits = 32; isSigned = false; t.i32(6, CT_UINT_32); break;
                default: break;
            }
            if (bits > 0) {
                t.structBegin(10);
                t.structBegin(10); // INTEGER
                t.i8(1, static_cast<int8_t>(bits));
                t.boolean(2, isSigned);
                t.structEnd();
                t.structEnd();
            }
            t.structEnd();
        }
        t.i64(3, static_cast<int64_t>(totalRows_));
        t.listBegin(4, T_STRUCT, static_cast<size_t>(numRowGroups_));
        footer.append(rowGroupMeta_);
        if (!metadata_.empty()) {
            t.listBegin(5, T_STRUCT, metadata_.size());
            for (size_t i = 0; i < metadata_.size(); i++) {
                t.push();
                t.binary(1, metadata_[i].first);
                t.binary(2, metadata_[i].second);
                t.structEnd();
            }
        }
        t.binary(6, options_.createdBy);
        t.listBegin(7, T_STRUCT, cols_.size()); // column_orders: TYPE_ORDER
        for (size_t i = 0; i < cols_.size(); i++) {
            t.push();
            t.structBegin(1);
            t.structEnd();
            t.structEnd();
        }
        footer.push_back(0);
        const uint32_t footerLen = static_cast<uint32_t>(footer.size());
        footer.append(reinterpret_cast<const char*>(&footerLen), 4);
        footer.append("PAR1", 4);
        writeAll(footer.data(), footer.size());
    }
    if (::close(fd_) != 0) {
        fail(std::string("close failed: ") + strerror(errno));
    }
    fd_ = -1;
    releaseColumns();
    rowGroupMeta_.clear();
    std::vector<uint8_t>().swap(encodeBuf_);
    std::vector<uint8_t>().swap(compressBuf_);
    return error_.empty();
}

// ---------------------------------------------------------------------------------------------
// Reader
// ---------------------------------------------------------------------------------------------
void ColumnData::clear() {
    size = 0;
    i32.clear();
    i64.clear();
    f32.clear();
    f64.clear();
    offsets.clear();
    bytes.clear();
}

Reader::Reader() : fd_(-1), fileSize_(0), numRows_(0), verifyCrc_(true) {}

Reader::~Reader() { close(); }

void Reader::close() {
    if (fd_ >= 0) {
        ::close(fd_);
        fd_ = -1;
    }
    columns_.clear();
    schema_.clear();
    rowGroups_.clear();
    metadata_.clear();
    createdBy_.clear();
    numRows_ = 0;
}

bool Reader::setError(const std::string& message) const {
    static std::mutex errorMutex;
    std::lock_guard<std::mutex> lock(errorMutex);
    if (error_.empty()) {
        error_ = message;
    }
    return false;
}

bool Reader::readAt(uint64_t offset, void* dst, size_t len) const {
    char* p = static_cast<char*>(dst);
    while (len > 0) {
        const ssize_t r = pread(fd_, p, len, static_cast<off_t>(offset));
        if (r < 0 && errno == EINTR) {
            continue;
        }
        if (r <= 0) {
            return setError("read failed");
        }
        p += r;
        offset += static_cast<uint64_t>(r);
        len -= static_cast<size_t>(r);
    }
    return true;
}

namespace {
void parseStatistics(ThriftIn& t, Statistics& st, bool signedOrder) {
    const int saved = t.structBegin();
    int id, type;
    std::string oldMin, oldMax, newMin, newMax;
    bool hasOldMin = false, hasOldMax = false, hasNewMin = false, hasNewMax = false;
    while (t.field(id, type)) {
        switch (id) {
            case 1: oldMax = t.str(); hasOldMax = true; break;
            case 2: oldMin = t.str(); hasOldMin = true; break;
            case 3: st.nullCount = t.zz(); st.hasNullCount = true; break;
            case 5: newMax = t.str(); hasNewMax = true; break;
            case 6: newMin = t.str(); hasNewMin = true; break;
            case 7: st.maxExact = type == T_TRUE; break;
            case 8: st.minExact = type == T_TRUE; break;
            default: t.skip(type);
        }
    }
    t.structEnd(saved);
    if (hasNewMin && hasNewMax) {
        st.hasMinMax = true;
        st.min.swap(newMin);
        st.max.swap(newMax);
    } else if (hasOldMin && hasOldMax && signedOrder) {
        st.hasMinMax = true;
        st.min.swap(oldMin);
        st.max.swap(oldMax);
    }
}

struct PageHeader {
    int type;
    int64_t uncompressedSize, compressedSize;
    bool hasCrc;
    uint32_t crc;
    int64_t numValues;
    int encoding;
    PageHeader() : type(-1), uncompressedSize(-1), compressedSize(-1), hasCrc(false), crc(0), numValues(0), encoding(0) {}
};

void parsePageHeader(ThriftIn& t, PageHeader& h) {
    int id, type;
    while (t.field(id, type)) {
        switch (id) {
            case 1: h.type = static_cast<int>(t.zz()); break;
            case 2: h.uncompressedSize = t.zz(); break;
            case 3: h.compressedSize = t.zz(); break;
            case 4: h.crc = static_cast<uint32_t>(t.zz()); h.hasCrc = true; break;
            case 5: { // DataPageHeader
                if (type != T_STRUCT) { t.skip(type); break; }
                const int saved = t.structBegin();
                int id2, type2;
                while (t.field(id2, type2)) {
                    if (id2 == 1) {
                        h.numValues = t.zz();
                    } else if (id2 == 2) {
                        h.encoding = static_cast<int>(t.zz());
                    } else {
                        t.skip(type2);
                    }
                }
                t.structEnd(saved);
                break;
            }
            default: t.skip(type);
        }
    }
}

template <typename T>
bool plainFixed(const uint8_t* p, size_t len, size_t n, std::vector<T>& out) {
    if (len / sizeof(T) < n) {
        return false;
    }
    const size_t base = out.size();
    out.resize(base + n);
    if (n != 0) {
        memcpy(out.data() + base, p, n * sizeof(T));
    }
    return true;
}

bool plainStrings(const uint8_t* p, size_t len, size_t n, ColumnData& out) {
    const uint8_t* end = p + len;
    if (out.offsets.empty()) {
        out.offsets.push_back(0);
    }
    // first pass: total size
    const uint8_t* q = p;
    size_t total = 0;
    for (size_t i = 0; i < n; i++) {
        if (end - q < 4) {
            return false;
        }
        const size_t l = load<uint32_t>(q);
        q += 4;
        if (static_cast<size_t>(end - q) < l) {
            return false;
        }
        q += l;
        total += l;
    }
    size_t pos = out.bytes.size();
    out.bytes.resize(pos + total);
    const size_t base = out.offsets.size();
    out.offsets.resize(base + n);
    char* dst = out.bytes.data();
    for (size_t i = 0; i < n; i++) {
        const size_t l = load<uint32_t>(p);
        if (l > 0) {
            memcpy(dst + pos, p + 4, l);
        }
        pos += l;
        out.offsets[base + i] = pos;
        p += 4 + l;
    }
    return true;
}

bool plainDecode(const uint8_t* p, size_t len, size_t n, int physical, ColumnData& out) {
    switch (physical) {
        case PT_INT32: return plainFixed<int32_t>(p, len, n, out.i32);
        case PT_INT64: return plainFixed<int64_t>(p, len, n, out.i64);
        case PT_FLOAT: return plainFixed<float>(p, len, n, out.f32);
        case PT_DOUBLE: return plainFixed<double>(p, len, n, out.f64);
        case PT_BYTE_ARRAY: return plainStrings(p, len, n, out);
        default: return false;
    }
}

size_t valueCount(const ColumnData& d, int physical) {
    switch (physical) {
        case PT_INT32: return d.i32.size();
        case PT_INT64: return d.i64.size();
        case PT_FLOAT: return d.f32.size();
        case PT_DOUBLE: return d.f64.size();
        default: return d.offsets.empty() ? 0 : d.offsets.size() - 1;
    }
}

} // namespace

bool Reader::open(const std::string& path) {
    close();
    error_.clear();
    fd_ = ::open(path.c_str(), O_RDONLY);
    if (fd_ < 0) {
        return setError("could not open " + path + ": " + strerror(errno));
    }
    struct stat st;
    if (fstat(fd_, &st) != 0) {
        return setError("could not stat " + path);
    }
    fileSize_ = static_cast<uint64_t>(st.st_size);
    uint8_t tail[8];
    if (fileSize_ < 12 || !readAt(fileSize_ - 8, tail, 8)) {
        return setError(path + " is not a parquet file");
    }
    if (memcmp(tail + 4, "PAR1", 4) != 0) {
        return setError(path + " is not a parquet file (encrypted footers are not supported)");
    }
    const uint32_t footerLen = load<uint32_t>(tail);
    if (static_cast<uint64_t>(footerLen) + 12 > fileSize_) {
        return setError("invalid footer length");
    }
    std::vector<uint8_t> footer(footerLen);
    if (!readAt(fileSize_ - 8 - footerLen, footer.data(), footerLen)) {
        return false;
    }

    ThriftIn t(footer.data(), footer.size());
    int id, type;
    bool nested = false, notRequired = false;
    while (t.field(id, type)) {
        if (id == 2 && type == T_LIST) { // schema
            int et;
            size_t n;
            t.listHeader(et, n);
            for (size_t i = 0; i < n && !t.err; i++) {
                const int saved = t.structBegin();
                int id2, type2;
                int physical = -1, repetition = 0, converted = -1, numChildren = 0;
                int logicalBits = 0;
                bool logicalSigned = true;
                std::string name;
                while (t.field(id2, type2)) {
                    switch (id2) {
                        case 1: physical = static_cast<int>(t.zz()); break;
                        case 3: repetition = static_cast<int>(t.zz()); break;
                        case 4: name = t.str(); break;
                        case 5: numChildren = static_cast<int>(t.zz()); break;
                        case 6: converted = static_cast<int>(t.zz()); break;
                        case 10: { // LogicalType union
                            if (type2 != T_STRUCT) { t.skip(type2); break; }
                            const int s2 = t.structBegin();
                            int id3, type3;
                            while (t.field(id3, type3)) {
                                if (id3 == 10 && type3 == T_STRUCT) { // IntType
                                    const int s3 = t.structBegin();
                                    int id4, type4;
                                    while (t.field(id4, type4)) {
                                        if (id4 == 1 && type4 == T_BYTE && t.p < t.end) {
                                            logicalBits = static_cast<int8_t>(*t.p++);
                                        } else if (id4 == 2) {
                                            logicalSigned = type4 == T_TRUE;
                                        } else {
                                            t.skip(type4);
                                        }
                                    }
                                    t.structEnd(s3);
                                } else {
                                    t.skip(type3);
                                }
                            }
                            t.structEnd(s2);
                            break;
                        }
                        default: t.skip(type2);
                    }
                }
                t.structEnd(saved);
                if (i == 0) {
                    continue; // root
                }
                if (numChildren > 0 || repetition == 2) {
                    nested = true;
                }
                if (repetition != 0) {
                    notRequired = true;
                }
                ColumnInfo info;
                info.name = name;
                info.type = TYPE_INT32;
                switch (physical) {
                    case PT_INT32:
                        if (converted == CT_INT_8 || (logicalBits == 8 && logicalSigned)) {
                            info.type = TYPE_INT8;
                        } else if (converted == CT_UINT_8 || (logicalBits == 8 && !logicalSigned)) {
                            info.type = TYPE_UINT8;
                        } else if (converted == CT_INT_16 || (logicalBits == 16 && logicalSigned)) {
                            info.type = TYPE_INT16;
                        } else if (converted == CT_UINT_32 || (logicalBits == 32 && !logicalSigned)) {
                            info.type = TYPE_UINT32;
                        }
                        break;
                    case PT_INT64: info.type = TYPE_INT64; break;
                    case PT_FLOAT: info.type = TYPE_FLOAT; break;
                    case PT_DOUBLE: info.type = TYPE_DOUBLE; break;
                    case PT_BYTE_ARRAY: info.type = TYPE_STRING; break;
                    default: break;
                }
                columns_.push_back(info);
                SchemaColumn sc;
                sc.physical = physical;
                schema_.push_back(sc);
            }
        } else if (id == 3) {
            numRows_ = static_cast<uint64_t>(t.zz());
        } else if (id == 4 && type == T_LIST) { // row groups
            int et;
            size_t n;
            t.listHeader(et, n);
            for (size_t i = 0; i < n && !t.err; i++) {
                rowGroups_.push_back(RowGroup());
                RowGroup& rg = rowGroups_.back();
                rg.numRows = 0;
                const int saved = t.structBegin();
                int id2, type2;
                while (t.field(id2, type2)) {
                    if (id2 == 1 && type2 == T_LIST) {
                        int et2;
                        size_t nc;
                        t.listHeader(et2, nc);
                        for (size_t c = 0; c < nc && !t.err; c++) {
                            Chunk ch;
                            ch.physical = -1;
                            ch.codec = 0;
                            ch.numValues = 0;
                            ch.start = 0;
                            ch.compressedSize = ch.uncompressedSize = 0;
                            ch.bloomOffset = ch.bloomLength = -1;
                            ch.columnIndexOffset = ch.columnIndexLength = -1;
                            ch.offsetIndexOffset = ch.offsetIndexLength = -1;
                            int64_t dataOffset = 0;
                            const int s2 = t.structBegin();
                            int id3, type3;
                            while (t.field(id3, type3)) {
                                if (id3 == 3 && type3 == T_STRUCT) { // ColumnMetaData
                                    const int s3 = t.structBegin();
                                    int id4, type4;
                                    while (t.field(id4, type4)) {
                                        switch (id4) {
                                            case 1: ch.physical = static_cast<int>(t.zz()); break;
                                            case 4: ch.codec = static_cast<int>(t.zz()); break;
                                            case 5: ch.numValues = static_cast<uint64_t>(t.zz()); break;
                                            case 6: ch.uncompressedSize = static_cast<uint64_t>(t.zz()); break;
                                            case 7: ch.compressedSize = static_cast<uint64_t>(t.zz()); break;
                                            case 9: dataOffset = t.zz(); break;
                                                                            case 12:
                                                if (type4 == T_STRUCT) {
                                                    // signed order: all supported numeric types; strings need min_value/max_value
                                                    parseStatistics(t, ch.stats, ch.physical != PT_BYTE_ARRAY);
                                                } else {
                                                    t.skip(type4);
                                                }
                                                break;
                                            case 14: ch.bloomOffset = t.zz(); break;
                                            case 15: ch.bloomLength = t.zz(); break;
                                            default: t.skip(type4);
                                        }
                                    }
                                    t.structEnd(s3);
                                } else if (id3 == 4) {
                                    ch.offsetIndexOffset = t.zz();
                                } else if (id3 == 5) {
                                    ch.offsetIndexLength = t.zz();
                                } else if (id3 == 6) {
                                    ch.columnIndexOffset = t.zz();
                                } else if (id3 == 7) {
                                    ch.columnIndexLength = t.zz();
                                } else {
                                    t.skip(type3);
                                }
                            }
                            t.structEnd(s2);
                            ch.start = static_cast<uint64_t>(dataOffset);
                            rg.chunks.push_back(ch);
                        }
                    } else if (id2 == 3) {
                        rg.numRows = static_cast<uint64_t>(t.zz());
                    } else {
                        t.skip(type2);
                    }
                }
                t.structEnd(saved);
            }
        } else if (id == 5 && type == T_LIST) { // key value metadata
            int et;
            size_t n;
            t.listHeader(et, n);
            for (size_t i = 0; i < n && !t.err; i++) {
                const int saved = t.structBegin();
                int id2, type2;
                std::string key, value;
                while (t.field(id2, type2)) {
                    if (id2 == 1) {
                        key = t.str();
                    } else if (id2 == 2) {
                        value = t.str();
                    } else {
                        t.skip(type2);
                    }
                }
                t.structEnd(saved);
                metadata_.push_back(std::make_pair(key, value));
            }
        } else if (id == 6 && type == T_BINARY) {
            createdBy_ = t.str();
        } else {
            t.skip(type);
        }
    }
    if (t.err) {
        return setError("corrupt parquet footer");
    }
    if (nested) {
        return setError("nested schemas are not supported");
    }
    if (notRequired) {
        return setError("only REQUIRED columns are supported (the file has OPTIONAL columns)");
    }
    for (size_t i = 0; i < rowGroups_.size(); i++) {
        if (rowGroups_[i].chunks.size() != columns_.size()) {
            return setError("corrupt parquet footer: column count mismatch");
        }
        for (size_t c = 0; c < columns_.size(); c++) {
            const Chunk& ch = rowGroups_[i].chunks[c];
            if (ch.start > fileSize_ || ch.compressedSize > fileSize_ - ch.start) {
                return setError("corrupt parquet footer: column chunk outside of the file");
            }
        }
    }
    return true;
}

int Reader::columnIndex(const std::string& name) const {
    for (size_t i = 0; i < columns_.size(); i++) {
        if (columns_[i].name == name) {
            return static_cast<int>(i);
        }
    }
    return -1;
}

bool Reader::getMetadata(const std::string& key, std::string& value) const {
    for (size_t i = 0; i < metadata_.size(); i++) {
        if (metadata_[i].first == key) {
            value = metadata_[i].second;
            return true;
        }
    }
    return false;
}

bool Reader::statistics(size_t rowGroup, size_t column, Statistics& out) const {
    if (rowGroup >= rowGroups_.size() || column >= columns_.size()) {
        return false;
    }
    out = rowGroups_[rowGroup].chunks[column].stats;
    return true;
}

uint64_t Reader::compressedSize(size_t rowGroup, size_t column) const {
    return rowGroups_[rowGroup].chunks[column].compressedSize;
}

uint64_t Reader::uncompressedSize(size_t rowGroup, size_t column) const {
    return rowGroups_[rowGroup].chunks[column].uncompressedSize;
}

Compression Reader::compression(size_t rowGroup, size_t column) const {
    const int codec = rowGroups_[rowGroup].chunks[column].codec;
    return codec == CODEC_SNAPPY ? COMPRESSION_SNAPPY
           : (codec == CODEC_ZSTD ? COMPRESSION_ZSTD : (codec == CODEC_GZIP ? COMPRESSION_GZIP : COMPRESSION_NONE));
}

bool Reader::readColumn(size_t column, ColumnData& out) const {
    out.clear();
    if (column >= columns_.size()) {
        return setError("column index out of range");
    }
    out.type = columns_[column].type;
    for (size_t rg = 0; rg < rowGroups_.size(); rg++) {
        if (!readColumn(rg, column, out, true)) {
            return false;
        }
    }
    if (out.type == TYPE_STRING && out.offsets.empty()) {
        out.offsets.push_back(0);
    }
    return true;
}

bool Reader::readColumn(size_t rowGroup, size_t column, ColumnData& out, bool append) const {
    if (fd_ < 0) {
        return setError("reader is not open");
    }
    if (rowGroup >= rowGroups_.size() || column >= columns_.size()) {
        return setError("row group or column index out of range");
    }
    if (!append) {
        out.clear();
    }
    out.type = columns_[column].type;
    const Chunk& ch = rowGroups_[rowGroup].chunks[column];
    const int physical = schema_[column].physical;
    if (physical != PT_INT32 && physical != PT_INT64 && physical != PT_FLOAT && physical != PT_DOUBLE
        && physical != PT_BYTE_ARRAY) {
        return setError("column " + columns_[column].name + " has an unsupported physical type");
    }
    bool codecOk = ch.codec == CODEC_UNCOMPRESSED || ch.codec == CODEC_SNAPPY || ch.codec == CODEC_ZSTD;
#ifdef HAVE_ZLIB
    codecOk = codecOk || ch.codec == CODEC_GZIP;
#endif
    if (!codecOk) {
        return setError("column " + columns_[column].name + " uses an unsupported compression codec");
    }
    if (physical == PT_BYTE_ARRAY && out.offsets.empty()) {
        out.offsets.push_back(0);
    }

    std::vector<uint8_t> chunk(static_cast<size_t>(ch.compressedSize) + 8);
    if (!readAt(ch.start, chunk.data(), static_cast<size_t>(ch.compressedSize))) {
        return false;
    }
    const std::string where = "column " + columns_[column].name + ": ";
    std::vector<uint8_t> page;
    ZSTD_DCtx* dctx = NULL;
    size_t pos = 0;
    uint64_t valuesRead = 0;
    bool good = true;
    while (good && valuesRead < ch.numValues && pos < ch.compressedSize) {
        ThriftIn t(chunk.data() + pos, static_cast<size_t>(ch.compressedSize) - pos);
        PageHeader h;
        parsePageHeader(t, h);
        if (t.err || h.compressedSize < 0 || h.uncompressedSize < 0) {
            good = setError(where + "corrupt page header");
            break;
        }
        pos = static_cast<size_t>(t.p - chunk.data());
        const size_t compSize = static_cast<size_t>(h.compressedSize);
        const size_t rawSize = static_cast<size_t>(h.uncompressedSize);
        if (compSize > ch.compressedSize - pos) {
            good = setError(where + "page exceeds the column chunk");
            break;
        }
        const uint8_t* body = chunk.data() + pos;
        pos += compSize;
        if (h.type != PAGE_DATA) {
            good = setError(where + "only v1 data pages are supported (no dictionary or v2 pages)");
            break;
        }
        if (verifyCrc_ && h.hasCrc && crc32(body, compSize) != h.crc) {
            good = setError(where + "page checksum mismatch");
            break;
        }
        const uint8_t* values = body;
        size_t valuesLen = compSize;
        if (ch.codec != CODEC_UNCOMPRESSED) {
            if (rawSize > (static_cast<size_t>(1) << 31)) {
                good = setError(where + "page too large");
                break;
            }
            page.resize(rawSize + 8);
            if (rawSize == 0) {
                // nothing to decompress
            } else if (ch.codec == CODEC_SNAPPY) {
                if (!snappyUncompress(body, compSize, page.data(), rawSize)) {
                    good = setError(where + "snappy decompression failed");
                    break;
                }
#ifdef HAVE_ZLIB
            } else if (ch.codec == CODEC_GZIP) {
                z_stream zs;
                memset(&zs, 0, sizeof(zs));
                bool gzOk = inflateInit2(&zs, 15 + 32) == Z_OK;
                if (gzOk) {
                    zs.next_in = const_cast<Bytef*>(body);
                    zs.avail_in = static_cast<uInt>(compSize);
                    zs.next_out = page.data();
                    zs.avail_out = static_cast<uInt>(rawSize);
                    gzOk = inflate(&zs, Z_FINISH) == Z_STREAM_END && zs.total_out == rawSize;
                    inflateEnd(&zs);
                }
                if (!gzOk) {
                    good = setError(where + "gzip decompression failed");
                    break;
                }
#endif
            } else {
                if (dctx == NULL) {
                    dctx = ZSTD_createDCtx();
                }
                const size_t r = ZSTD_decompressDCtx(dctx, page.data(), rawSize, body, compSize);
                if (ZSTD_isError(r) || r != rawSize) {
                    good = setError(where + "zstd decompression failed");
                    break;
                }
            }
            values = page.data();
            valuesLen = rawSize;
        }
        if (h.numValues < 0 || static_cast<uint64_t>(h.numValues) > (static_cast<uint64_t>(1) << 31)) {
            good = setError(where + "corrupt page header");
            break;
        }
        const size_t numValues = static_cast<size_t>(h.numValues);
        const size_t base = valueCount(out, physical);
        bool ok = true;
        switch (h.encoding) {
            case ENC_PLAIN:
                ok = plainDecode(values, valuesLen, numValues, physical, out);
                break;
            case ENC_DELTA_BINARY_PACKED: {
                size_t consumed = 0;
                if (physical == PT_INT32) {
                    ok = deltaDecode<int32_t, uint32_t>(values, valuesLen, out.i32, consumed, numValues);
                } else if (physical == PT_INT64) {
                    ok = deltaDecode<int64_t, uint64_t>(values, valuesLen, out.i64, consumed, numValues);
                } else {
                    ok = false;
                }
                break;
            }
            case ENC_DELTA_LENGTH_BYTE_ARRAY: {
                if (physical != PT_BYTE_ARRAY) {
                    ok = false;
                    break;
                }
                std::vector<int32_t> lens;
                size_t consumed = 0;
                ok = deltaDecode<int32_t, uint32_t>(values, valuesLen, lens, consumed, numValues) && lens.size() == numValues;
                if (!ok) {
                    break;
                }
                uint64_t total = 0;
                for (size_t i = 0; i < lens.size(); i++) {
                    if (lens[i] < 0) {
                        ok = false;
                        break;
                    }
                    total += static_cast<uint64_t>(lens[i]);
                }
                if (!ok || total > valuesLen - consumed) {
                    ok = false;
                    break;
                }
                size_t bpos = out.bytes.size();
                out.bytes.insert(out.bytes.end(), reinterpret_cast<const char*>(values + consumed),
                                 reinterpret_cast<const char*>(values + consumed + total));
                const size_t obase = out.offsets.size();
                out.offsets.resize(obase + lens.size());
                for (size_t i = 0; i < lens.size(); i++) {
                    bpos += static_cast<size_t>(lens[i]);
                    out.offsets[obase + i] = bpos;
                }
                break;
            }
            default:
                good = setError(where + "unsupported encoding " + std::to_string(h.encoding)
                                + " (supported: PLAIN, DELTA_BINARY_PACKED, DELTA_LENGTH_BYTE_ARRAY)");
                break;
        }
        if (!good) {
            break;
        }
        if (!ok || valueCount(out, physical) != base + numValues) {
            good = setError(where + "corrupt data page");
            break;
        }
        out.size += numValues;
        valuesRead += numValues;
    }
    if (dctx != NULL) {
        ZSTD_freeDCtx(dctx);
    }
    if (good && valuesRead != ch.numValues) {
        good = setError(where + "column chunk holds fewer values than its metadata says");
    }
    return good;
}

size_t Reader::bloomFilterBytes(size_t rowGroup, size_t column) const {
    if (rowGroup >= rowGroups_.size() || column >= columns_.size()) {
        return 0;
    }
    const Chunk& ch = rowGroups_[rowGroup].chunks[column];
    if (ch.bloomOffset <= 0 || static_cast<uint64_t>(ch.bloomOffset) >= fileSize_) {
        return 0;
    }
    uint8_t head[64];
    const size_t n = static_cast<size_t>(std::min<uint64_t>(sizeof(head), fileSize_ - static_cast<uint64_t>(ch.bloomOffset)));
    if (!readAt(static_cast<uint64_t>(ch.bloomOffset), head, n)) {
        return 0;
    }
    ThriftIn t(head, n);
    int id, type;
    int64_t numBytes = 0;
    while (t.field(id, type)) {
        if (id == 1) {
            numBytes = t.zz();
        } else {
            t.skip(type);
        }
    }
    return t.err || numBytes < 0 ? 0 : static_cast<size_t>(numBytes);
}

int Reader::bloomFilterContains(size_t rowGroup, size_t column, const void* value, size_t len) const {
    if (rowGroup >= rowGroups_.size() || column >= columns_.size()) {
        return -1;
    }
    const Chunk& ch = rowGroups_[rowGroup].chunks[column];
    if (ch.bloomOffset <= 0 || static_cast<uint64_t>(ch.bloomOffset) >= fileSize_) {
        return -1;
    }
    uint8_t head[64];
    const size_t n = static_cast<size_t>(std::min<uint64_t>(sizeof(head), fileSize_ - static_cast<uint64_t>(ch.bloomOffset)));
    if (!readAt(static_cast<uint64_t>(ch.bloomOffset), head, n)) {
        return -1;
    }
    ThriftIn t(head, n);
    int id, type;
    int64_t numBytes = 0;
    while (t.field(id, type)) {
        if (id == 1) {
            numBytes = t.zz();
        } else {
            t.skip(type);
        }
    }
    if (t.err || numBytes < 32 || numBytes % 32 != 0) {
        return -1;
    }
    const uint64_t bitsetStart = static_cast<uint64_t>(ch.bloomOffset) + static_cast<uint64_t>(t.p - head);
    if (bitsetStart + static_cast<uint64_t>(numBytes) > fileSize_) {
        return -1;
    }
    const uint64_t h = xxhash64(value, len, 0);
    const uint64_t blocks = static_cast<uint64_t>(numBytes) / 32;
    const uint64_t block = ((h >> 32) * blocks) >> 32;
    uint32_t b[8];
    if (!readAt(bitsetStart + block * 32, b, 32)) {
        return -1;
    }
    return bloomCheckBlock(b, h) ? 1 : 0;
}

bool Reader::pageIndex(size_t rowGroup, size_t column, std::vector<PageIndexEntry>& out) const {
    out.clear();
    if (rowGroup >= rowGroups_.size() || column >= columns_.size()) {
        return false;
    }
    const Chunk& ch = rowGroups_[rowGroup].chunks[column];
    if (ch.offsetIndexOffset <= 0 || ch.offsetIndexLength <= 0
        || static_cast<uint64_t>(ch.offsetIndexOffset) + static_cast<uint64_t>(ch.offsetIndexLength) > fileSize_) {
        return false;
    }
    std::vector<uint8_t> buf(static_cast<size_t>(ch.offsetIndexLength));
    if (!readAt(static_cast<uint64_t>(ch.offsetIndexOffset), buf.data(), buf.size())) {
        return false;
    }
    {
        ThriftIn t(buf.data(), buf.size());
        int id, type;
        while (t.field(id, type)) {
            if (id == 1 && type == T_LIST) {
                int et;
                size_t n;
                t.listHeader(et, n);
                for (size_t i = 0; i < n && !t.err; i++) {
                    PageIndexEntry e;
                    e.offset = 0;
                    e.compressedSize = 0;
                    e.firstRow = 0;
                    const int saved = t.structBegin();
                    int id2, type2;
                    while (t.field(id2, type2)) {
                        if (id2 == 1) {
                            e.offset = static_cast<uint64_t>(t.zz());
                        } else if (id2 == 2) {
                            e.compressedSize = static_cast<uint32_t>(t.zz());
                        } else if (id2 == 3) {
                            e.firstRow = static_cast<uint64_t>(t.zz());
                        } else {
                            t.skip(type2);
                        }
                    }
                    t.structEnd(saved);
                    out.push_back(e);
                }
            } else {
                t.skip(type);
            }
        }
        if (t.err) {
            return false;
        }
    }
    if (ch.columnIndexOffset > 0 && ch.columnIndexLength > 0
        && static_cast<uint64_t>(ch.columnIndexOffset) + static_cast<uint64_t>(ch.columnIndexLength) <= fileSize_) {
        buf.resize(static_cast<size_t>(ch.columnIndexLength));
        if (!readAt(static_cast<uint64_t>(ch.columnIndexOffset), buf.data(), buf.size())) {
            return false;
        }
        ThriftIn t(buf.data(), buf.size());
        int id, type;
        while (t.field(id, type)) {
            if ((id == 2 || id == 3) && type == T_LIST) {
                int et;
                size_t n;
                t.listHeader(et, n);
                for (size_t i = 0; i < n && !t.err; i++) {
                    const std::string v = t.str();
                    if (i < out.size()) {
                        (id == 2 ? out[i].min : out[i].max) = v;
                    }
                }
            } else {
                t.skip(type);
            }
        }
        if (t.err) {
            return false;
        }
    }
    return true;
}

} // namespace mmparquet
