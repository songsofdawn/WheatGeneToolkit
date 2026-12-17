// Streaming substitution-only matcher for the two wheat assemblies.
// Compile with scripts/build_wheat_scan.py. Coordinates are block-relative.
#include <array>
#include <cstdint>
#include <cstring>

#ifdef _WIN32
#define EXPORT extern "C" __declspec(dllexport)
#else
#define EXPORT extern "C"
#endif

struct Pattern {
    uint64_t code, mask;
    int length;
};
struct Hit {
    uint32_t start, pattern;
    uint64_t mismatches;
};

// One table per disjoint 6-mer. With <=2 substitutions in an 18-24 nt
// binding site at least one of these three words must be identical.
struct Matcher {
    uint64_t table[3][4096]{};
    Pattern patterns[64]{};
    int8_t bases[256];
    Matcher() {
        std::memset(bases, -2, sizeof bases);
        for (unsigned char c : "NRYKMSWBDHVnrykmswbdhv")
            if (c) bases[c] = -1;
        for (int i = 0; i < 4; i++) {
            bases[unsigned("ACGT"[i])] = i;
            bases[unsigned("acgt"[i])] = i;
        }
    }
};

EXPORT Matcher* make_matcher(const char** oligos, int count) {
    if (count > 64 || count < 1) return nullptr;
    auto *m = new Matcher();
    for (int i = 0; i < count; ++i) {
        auto &p = m->patterns[i];
        p.length = int(std::strlen(oligos[i]));
        if (p.length < 18 || p.length > 24) { delete m; return nullptr; }
        for (int k = 0; k < p.length; ++k) {
            int v = m->bases[(unsigned char)oligos[i][k]];
            if (v < 0) { delete m; return nullptr; }
            p.code = (p.code << 2) | v;
        }
        p.mask = (uint64_t(1) << (2 * p.length)) - 1;
        for (int j = 0; j < 3; ++j)
            m->table[j][(p.code >> (12*j)) & 4095] |= uint64_t(1) << i;
    }
    return m;
}
EXPORT void free_matcher(Matcher *m) { delete m; }

// Each block starts at a FASTA line boundary, with up to one line of
// preceding context. Do not duplicate matches ending in that context.
EXPORT int scan_block(const Matcher *m, const unsigned char *data, int bytes,
                      int width, int stride, int length, int skip, Hit *hits, int capacity) {
    int used = 0, run = 0, pos = 0, index = 0;
    uint64_t word = 0;
    while (pos < length) {
        int limit = (length - pos < width) ? length : pos + width;
        if (index + limit - pos > bytes) return -2;
        while (pos < limit) {
            const int v = m->bases[data[index++]];
            ++pos;
            if (v < 0) {
                if (v == -2) return -2;
                run = 0;
                continue;
            }
            word = (word << 2) | v;
            if (++run < 18 || pos <= skip) continue;
            uint64_t matches = m->table[0][word & 4095] |
                               m->table[1][(word >> 12) & 4095] |
                               m->table[2][(word >> 24) & 4095];
            while (matches) {
                int i = __builtin_ctzll(matches);
                matches &= matches - 1;
                const auto &p = m->patterns[i];
                const uint64_t x = (word ^ p.code) & p.mask;
                uint64_t diffs = (x | (x >> 1)) & 0x5555555555555555ULL;
                uint64_t rest = diffs & (diffs - 1);
                if ((rest & (rest - 1)) || run < p.length) continue;
                if (used >= capacity) return -1;
                hits[used++] = {uint32_t(pos - p.length), uint32_t(i), diffs};
            }
        }
        if (pos < length) {
            if (index + stride - width > bytes || data[index + stride - width - 1] != '\n')
                return -2;
            index += stride - width;
        }
    }
    return used;
}
