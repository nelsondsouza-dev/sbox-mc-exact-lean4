// Clean CPU C++ exact-RREF replica of release_bundle/src/mc_exact_gpu.cu
// for Track L2 Pillar 2 (Equal-Compute Multi-Seed SA Ablation).
// Implements bit-sliced 64-bit GF(2) incremental RREF for n=6, exact energy
// E = r_weight * r_def + w_ham, --fixed-prefix P, layer schedules, exact
// gate-mutation neighborhood, SLP<->(L,R) conversion, and exhaustive 2^6 verification.

#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <limits.h>

#include <algorithm>
#include <atomic>
#include <chrono>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <mutex>
#include <numeric>
#include <sstream>
#include <string>
#include <thread>
#include <vector>

namespace fs = std::filesystem;

static constexpr int MAXN = 6;
static constexpr int MAXM = 6;
static constexpr int MAXK = 24;
static constexpr int MAX_FIXED = 32;
static constexpr int MAX_FIXED_EXT = MAXN + MAX_FIXED;       // 38
static constexpr int MAX_WIRES = MAXN + MAX_FIXED + MAXK;    // 62 <= 64

// ============================================================================
// Xoshiro256** RNG (matches mc_exact_gpu.cu)
// ============================================================================

struct Xoshiro {
    uint64_t s[4];

    explicit Xoshiro(uint64_t seed = 1ULL) {
        for (int i = 0; i < 4; ++i) {
            seed += 0x9e3779b97f4a7c15ULL;
            uint64_t z = seed;
            z = (z ^ (z >> 30)) * 0xbf58476d1ce4e5b9ULL;
            z = (z ^ (z >> 27)) * 0x94d049bb133111ebULL;
            s[i] = z ^ (z >> 31);
        }
    }

    inline uint64_t next64() {
        uint64_t r = s[0] + s[3];
        r = ((r << 23) | (r >> 41)) + s[0];
        uint64_t t = s[1] << 17;
        s[2] ^= s[0];
        s[3] ^= s[1];
        s[1] ^= s[2];
        s[0] ^= s[3];
        s[2] ^= t;
        s[3] = (s[3] << 45) | (s[3] >> 19);
        return r;
    }

    inline uint32_t uniform(uint32_t n) {
        uint64_t r = next64();
        return (uint32_t)(((uint64_t)(uint32_t)(r >> 32) * (uint64_t)n) >> 32);
    }

    inline float u01() {
        uint64_t r = next64();
        return (float)(r >> 40) * (1.0f / 16777216.0f);
    }
};

static inline int first_bit64(uint64_t v) {
    return (v == 0ULL) ? -1 : __builtin_ctzll(v);
}

static inline int popcnt64(uint64_t v) {
    return __builtin_popcountll(v);
}

static inline int pick_set_bit64(uint64_t mask, Xoshiro& rng) {
    int cnt = popcnt64(mask);
    int k = (int)rng.uniform((uint32_t)cnt);
    while (k > 0) {
        mask &= (mask - 1ULL);
        --k;
    }
    return __builtin_ctzll(mask);
}

// ============================================================================
// Problem, Fixed-Prefix RREF Basis, and Layer Setup
// ============================================================================

struct GatePair {
    uint64_t L;
    uint64_t R;
};

struct Problem6 {
    std::string name;
    int N = 6;
    int M = 6;
    int P_fixed = 0;
    int n_ext = 6;
    int ax_nb = 0;
    uint64_t X[MAXN]{};
    uint64_t X_ext[MAX_FIXED_EXT]{};
    uint64_t Y_tt[MAXM]{};
    uint64_t Y_tt_red[MAXM]{};
    uint64_t AX_ext_basis[1 + MAX_FIXED_EXT]{};
    int AX_ext_piv[1 + MAX_FIXED_EXT]{};
    std::vector<GatePair> prefix_gates;
    std::vector<int> lut;

    void init_from_lut(const std::string& pname, const std::vector<int>& in_lut, int m_out = 6) {
        name = pname;
        N = 6;
        M = m_out;
        lut = in_lut;
        P_fixed = 0;
        n_ext = N;
        ax_nb = 0;
        prefix_gates.clear();
        for (int i = 0; i < N; ++i) {
            uint64_t tt = 0ULL;
            for (int v = 0; v < 64; ++v) {
                if ((v >> i) & 1) tt |= (1ULL << v);
            }
            X[i] = tt;
            X_ext[i] = tt;
        }
        for (int q = 0; q < M; ++q) {
            uint64_t tt = 0ULL;
            for (int v = 0; v < 64; ++v) {
                if ((lut[v] >> q) & 1) tt |= (1ULL << v);
            }
            Y_tt[q] = tt;
        }
        rebuild_ax_and_targets();
    }

    void rebuild_ax_and_targets() {
        uint64_t one = ~0ULL;
        int nw = 0;
        auto add_ax = [&](uint64_t cur) {
            for (int b = 0; b < nw; ++b) {
                if ((cur >> AX_ext_piv[b]) & 1ULL) cur ^= AX_ext_basis[b];
            }
            int p = first_bit64(cur);
            if (p < 0) return;
            for (int b = 0; b < nw; ++b) {
                if ((AX_ext_basis[b] >> p) & 1ULL) AX_ext_basis[b] ^= cur;
            }
            AX_ext_basis[nw] = cur;
            AX_ext_piv[nw] = p;
            ++nw;
        };
        add_ax(one);
        for (int i = 0; i < n_ext; ++i) add_ax(X_ext[i]);
        ax_nb = nw;

        for (int q = 0; q < M; ++q) {
            uint64_t r = Y_tt[q];
            for (int b = 0; b < ax_nb; ++b) {
                if ((r >> AX_ext_piv[b]) & 1ULL) r ^= AX_ext_basis[b];
            }
            Y_tt_red[q] = r;
        }
    }

    void apply_fixed_prefix(const std::vector<GatePair>& warm, int fixed_p) {
        if (fixed_p < 0 || fixed_p > MAX_FIXED || fixed_p > (int)warm.size()) {
            fprintf(stderr, "Error: invalid fixed_prefix=%d (warm size=%zu)\n", fixed_p, warm.size());
            exit(1);
        }
        P_fixed = fixed_p;
        prefix_gates.assign(warm.begin(), warm.begin() + fixed_p);
        for (int i = 0; i < N; ++i) X_ext[i] = X[i];
        for (int j = 0; j < fixed_p; ++j) {
            uint64_t lm = warm[j].L, rm = warm[j].R;
            uint64_t max_mask = (1ULL << (N + j)) - 1ULL;
            if (lm == 0ULL || rm == 0ULL || lm == rm || lm > max_mask || rm > max_mask) {
                fprintf(stderr, "Error: illegal fixed prefix gate %d\n", j);
                exit(1);
            }
            uint64_t lv = 0ULL, rv = 0ULL;
            for (int idx = 0; idx < N + j; ++idx) {
                if ((lm >> idx) & 1ULL) lv ^= X_ext[idx];
                if ((rm >> idx) & 1ULL) rv ^= X_ext[idx];
            }
            X_ext[N + j] = lv & rv;
        }
        n_ext = N + fixed_p;
        rebuild_ax_and_targets();
    }
};

struct LayerSetup {
    std::vector<int> gate_layer;
    uint64_t allowed_mask[MAXK]{};
    uint8_t allowed_bits[MAXK][MAX_WIRES]{};
    int n_allowed[MAXK]{};
};

static LayerSetup build_layers(int N, int P, int K, int max_ad, const std::vector<int>& layer_sizes) {
    LayerSetup ls;
    ls.gate_layer.assign(K, 1);

    if (!layer_sizes.empty()) {
        int sum = 0;
        for (int sz : layer_sizes) {
            if (sz < 0) { fprintf(stderr, "Error: negative layer size\n"); exit(1); }
            sum += sz;
        }
        if (sum != K) {
            fprintf(stderr, "Error: sum(layer_sizes)=%d != K=%d\n", sum, K);
            exit(1);
        }
        int idx = 0;
        for (int d = 0; d < (int)layer_sizes.size(); ++d) {
            for (int c = 0; c < layer_sizes[d]; ++c) {
                ls.gate_layer[idx++] = d + 1;
            }
        }
    } else if (max_ad > 0) {
        int eff_D = std::min(max_ad, K);
        int base = K / eff_D;
        int rem = K % eff_D;
        int idx = 0;
        for (int d = 1; d <= eff_D; ++d) {
            int cnt = base + (d <= rem ? 1 : 0);
            for (int c = 0; c < cnt; ++c) {
                ls.gate_layer[idx++] = d;
            }
        }
    }

    int n_ext = N + P;
    bool constrained = (max_ad > 0 || !layer_sizes.empty());
    for (int j = 0; j < K; ++j) {
        uint64_t mask = (1ULL << n_ext) - 1ULL;
        for (int p = 0; p < j; ++p) {
            if (!constrained || ls.gate_layer[p] < ls.gate_layer[j]) {
                mask |= (1ULL << (n_ext + p));
            }
        }
        ls.allowed_mask[j] = mask;
        int cnt = 0;
        for (int b = 0; b < n_ext + j; ++b) {
            if ((mask >> b) & 1ULL) {
                ls.allowed_bits[j][cnt++] = (uint8_t)b;
            }
        }
        ls.n_allowed[j] = cnt;
    }
    return ls;
}

// ============================================================================
// Exact Bit-Sliced 64-bit GF(2) Incremental RREF Evaluator (matches eval_64)
// ============================================================================

static inline int eval_64(
    const Problem6& P, const uint64_t* L, const uint64_t* R,
    int K, int r_weight, int& out_rdef, int& out_wt)
{
    uint64_t tt[MAXK];
    uint64_t basis[MAXK];
    int piv[MAXK];
    uint64_t res_elim[MAXM];
    int nb = 0;
    const int n_ext = P.n_ext;
    const int ax_nb = P.ax_nb;

    for (int j = 0; j < K; ++j) {
        uint64_t lm = L[j];
        uint64_t rm = R[j];
        uint64_t lv = 0ULL, rv = 0ULL;
        // Iterate set bits directly for speed without changing semantics
        uint64_t l_ext = lm & ((n_ext < 64) ? ((1ULL << n_ext) - 1ULL) : ~0ULL);
        uint64_t r_ext = rm & ((n_ext < 64) ? ((1ULL << n_ext) - 1ULL) : ~0ULL);
        while (l_ext) {
            int i = __builtin_ctzll(l_ext);
            lv ^= P.X_ext[i];
            l_ext &= (l_ext - 1ULL);
        }
        while (r_ext) {
            int i = __builtin_ctzll(r_ext);
            rv ^= P.X_ext[i];
            r_ext &= (r_ext - 1ULL);
        }
        uint64_t l_suf = lm >> n_ext;
        uint64_t r_suf = rm >> n_ext;
        while (l_suf) {
            int p = __builtin_ctzll(l_suf);
            lv ^= tt[p];
            l_suf &= (l_suf - 1ULL);
        }
        while (r_suf) {
            int p = __builtin_ctzll(r_suf);
            rv ^= tt[p];
            r_suf &= (r_suf - 1ULL);
        }

        uint64_t cur = lv & rv;
        tt[j] = cur;

        for (int b = 0; b < ax_nb; ++b) {
            if ((cur >> P.AX_ext_piv[b]) & 1ULL) cur ^= P.AX_ext_basis[b];
        }
        for (int b = 0; b < nb; ++b) {
            if ((cur >> piv[b]) & 1ULL) cur ^= basis[b];
        }
        int p = first_bit64(cur);
        if (p >= 0) {
            for (int b = 0; b < nb; ++b) {
                if ((basis[b] >> p) & 1ULL) basis[b] ^= cur;
            }
            basis[nb] = cur;
            piv[nb] = p;
            ++nb;
        }
    }

    int wt = 0;
    int nz = 0;
    for (int q = 0; q < P.M; ++q) {
        uint64_t r = P.Y_tt_red[q];
        for (int b = 0; b < nb; ++b) {
            if ((r >> piv[b]) & 1ULL) r ^= basis[b];
        }
        int w = popcnt64(r);
        wt += w;
        if (w > 0) {
            res_elim[nz++] = r;
        }
    }

    int rdef = 0;
    for (int i = 0; i < nz; ++i) {
        uint64_t ri = res_elim[i];
        int p = first_bit64(ri);
        if (p < 0) continue;
        ++rdef;
        for (int j = i + 1; j < nz; ++j) {
            if ((res_elim[j] >> p) & 1ULL) res_elim[j] ^= ri;
        }
    }

    out_rdef = rdef;
    out_wt = wt;
    return rdef * r_weight + wt;
}

// Reference bit-by-bit evaluator identical to mc_exact_gpu.cu::evaluate_host (for self-test)
static int eval_reference(
    const Problem6& P, const uint64_t* L, const uint64_t* R,
    int K, int r_weight, int& out_rdef, int& out_wt)
{
    uint64_t tt[MAXK]{};
    uint64_t basis[MAXK]{};
    int piv[MAXK]{};
    uint64_t res_elim[MAXM]{};
    int nb = 0;
    for (int j = 0; j < K; ++j) {
        uint64_t lv = 0ULL, rv = 0ULL;
        for (int i = 0; i < P.n_ext; ++i) {
            if ((L[j] >> i) & 1ULL) lv ^= P.X_ext[i];
            if ((R[j] >> i) & 1ULL) rv ^= P.X_ext[i];
        }
        for (int p = 0; p < j; ++p) {
            if ((L[j] >> (P.n_ext + p)) & 1ULL) lv ^= tt[p];
            if ((R[j] >> (P.n_ext + p)) & 1ULL) rv ^= tt[p];
        }
        tt[j] = lv & rv;
        uint64_t cur = tt[j];
        for (int b = 0; b < P.ax_nb; ++b)
            if ((cur >> P.AX_ext_piv[b]) & 1ULL) cur ^= P.AX_ext_basis[b];
        for (int b = 0; b < nb; ++b)
            if ((cur >> piv[b]) & 1ULL) cur ^= basis[b];
        int p = first_bit64(cur);
        if (p >= 0) {
            for (int b = 0; b < nb; ++b)
                if ((basis[b] >> p) & 1ULL) basis[b] ^= cur;
            basis[nb] = cur;
            piv[nb] = p;
            ++nb;
        }
    }
    int wt = 0, nz = 0;
    for (int q = 0; q < P.M; ++q) {
        uint64_t r = P.Y_tt_red[q];
        for (int b = 0; b < nb; ++b)
            if ((r >> piv[b]) & 1ULL) r ^= basis[b];
        int w = popcnt64(r);
        wt += w;
        if (w > 0) res_elim[nz++] = r;
    }
    int rdef = 0;
    for (int i = 0; i < nz; ++i) {
        int p = first_bit64(res_elim[i]);
        if (p < 0) continue;
        ++rdef;
        for (int j = i + 1; j < nz; ++j)
            if ((res_elim[j] >> p) & 1ULL) res_elim[j] ^= res_elim[i];
    }
    out_rdef = rdef;
    out_wt = wt;
    return rdef * r_weight + wt;
}

static int compute_and_depth(int N, int K, const uint64_t* L, const uint64_t* R) {
    std::vector<int> depth(1 + N + K, 0);
    int max_d = 0;
    for (int j = 0; j < K; ++j) {
        int dL = 0, dR = 0;
        for (int idx = 0; idx < N + j; ++idx) {
            if ((L[j] >> idx) & 1ULL) dL = std::max(dL, depth[1 + idx]);
            if ((R[j] >> idx) & 1ULL) dR = std::max(dR, depth[1 + idx]);
        }
        depth[1 + N + j] = 1 + std::max(dL, dR);
        max_d = std::max(max_d, depth[1 + N + j]);
    }
    return max_d;
}

static bool extract_and_verify(
    const Problem6& P, const uint64_t* L, const uint64_t* R, int K,
    int& out_and_depth, std::vector<uint64_t>* out_masks_ptr = nullptr)
{
    int N = P.N, M = P.M;
    int NW = 1 + N + K;
    std::vector<uint64_t> wires(NW, 0ULL);
    wires[0] = ~0ULL;
    for (int i = 0; i < N; ++i) wires[1 + i] = P.X[i];

    for (int j = 0; j < K; ++j) {
        uint64_t lv = 0ULL, rv = 0ULL;
        for (int i = 0; i < N; ++i) {
            if ((L[j] >> i) & 1ULL) lv ^= P.X[i];
            if ((R[j] >> i) & 1ULL) rv ^= P.X[i];
        }
        for (int p = 0; p < j; ++p) {
            if ((L[j] >> (N + p)) & 1ULL) lv ^= wires[1 + N + p];
            if ((R[j] >> (N + p)) & 1ULL) rv ^= wires[1 + N + p];
        }
        wires[1 + N + j] = lv & rv;
    }

    std::vector<uint64_t> B(NW, 0ULL);
    std::vector<uint64_t> C(NW, 0ULL);
    std::vector<int> piv(NW, -1);
    int nb = 0;
    for (int w = 0; w < NW; ++w) {
        uint64_t cur = wires[w];
        uint64_t coef = (1ULL << w);
        for (int b = 0; b < nb; ++b) {
            if ((cur >> piv[b]) & 1ULL) {
                cur ^= B[b];
                coef ^= C[b];
            }
        }
        int p = first_bit64(cur);
        if (p >= 0) {
            B[nb] = cur;
            C[nb] = coef;
            piv[nb] = p;
            ++nb;
        }
    }

    std::vector<uint64_t> out_masks(M, 0ULL);
    for (int q = 0; q < M; ++q) {
        uint64_t cur = P.Y_tt[q];
        uint64_t coef = 0ULL;
        for (int b = 0; b < nb; ++b) {
            if ((cur >> piv[b]) & 1ULL) {
                cur ^= B[b];
                coef ^= C[b];
            }
        }
        if (cur != 0ULL) return false;
        out_masks[q] = coef;
    }

    // Exhaustive 2^6 gate-by-gate simulation
    for (int j = 0; j < K; ++j) {
        uint64_t max_mask = (1ULL << (N + j)) - 1ULL;
        if (L[j] == 0ULL || R[j] == 0ULL || L[j] == R[j] ||
            L[j] > max_mask || R[j] > max_mask) {
            return false;
        }
    }
    std::vector<uint8_t> sim_wires(NW, 0);
    for (int v = 0; v < 64; ++v) {
        sim_wires[0] = 1;
        for (int i = 0; i < N; ++i) sim_wires[1 + i] = (uint8_t)((v >> i) & 1);
        for (int j = 0; j < K; ++j) {
            uint8_t lv = 0, rv = 0;
            uint64_t lm = L[j], rm = R[j];
            for (int idx = 0; idx < N + j; ++idx) {
                if ((lm >> idx) & 1ULL) lv ^= sim_wires[1 + idx];
                if ((rm >> idx) & 1ULL) rv ^= sim_wires[1 + idx];
            }
            sim_wires[1 + N + j] = lv & rv;
        }
        for (int q = 0; q < M; ++q) {
            uint8_t got = 0;
            uint64_t om = out_masks[q];
            for (int idx = 0; idx < NW; ++idx) {
                if ((om >> idx) & 1ULL) got ^= sim_wires[idx];
            }
            uint8_t exp_bit = (uint8_t)((P.Y_tt[q] >> v) & 1ULL);
            if (got != exp_bit) return false;
        }
    }

    out_and_depth = compute_and_depth(N, K, L, R);
    if (out_masks_ptr) *out_masks_ptr = out_masks;
    return true;
}

// ============================================================================
// JSON Parsers (both SLP JSON and (L,R) JSON)
// ============================================================================

static std::string read_file_str(const std::string& path) {
    std::ifstream f(path);
    if (!f) {
        fprintf(stderr, "Error: cannot open '%s'\n", path.c_str());
        exit(1);
    }
    return std::string((std::istreambuf_iterator<char>(f)), std::istreambuf_iterator<char>());
}

static bool parse_int_array_after_key(const std::string& s, const char* key, std::vector<int>& out) {
    out.clear();
    size_t search_from = 0;
    if (key) {
        std::string pat = std::string("\"") + key + "\"";
        size_t kpos = s.find(pat);
        if (kpos == std::string::npos) return false;
        size_t colon = s.find(':', kpos + pat.size());
        if (colon == std::string::npos) return false;
        search_from = colon + 1;
    }
    size_t pos = s.find('[', search_from);
    size_t end = s.find(']', pos == std::string::npos ? 0 : pos);
    if (pos == std::string::npos || end == std::string::npos) return false;
    std::string sub = s.substr(pos + 1, end - pos - 1);
    const char* p = sub.c_str();
    while (*p) {
        while (*p && (*p == ' ' || *p == '\t' || *p == '\n' || *p == '\r' || *p == ',')) ++p;
        if (!*p) break;
        char* ep = nullptr;
        long v = strtol(p, &ep, 0);
        if (ep == p) return false;
        out.push_back((int)v);
        p = ep;
    }
    return true;
}

static bool parse_uint_after_key(const std::string& s, size_t start, size_t end, const char* key, uint64_t& val) {
    std::string pat = std::string("\"") + key + "\"";
    size_t pos = s.find(pat, start);
    if (pos == std::string::npos || pos >= end) return false;
    pos = s.find(':', pos + pat.size());
    if (pos == std::string::npos || pos >= end) return false;
    ++pos;
    while (pos < end && (s[pos] == ' ' || s[pos] == '\t' || s[pos] == '\n' || s[pos] == '\r')) ++pos;
    if (pos >= end || s[pos] < '0' || s[pos] > '9') return false;
    char* ep = nullptr;
    val = strtoull(s.c_str() + pos, &ep, 10);
    return ep != (s.c_str() + pos);
}

struct LoadedCircuit {
    std::string name;
    int n_in = 6;
    int n_out = 6;
    std::vector<int> lut;
    std::vector<GatePair> gates;
    std::vector<int> gate_layers;
};

static LoadedCircuit load_circuit_json(const std::string& path) {
    std::string s = read_file_str(path);
    LoadedCircuit lc;
    lc.name = fs::path(path).stem().string();
    parse_int_array_after_key(s, "lut", lc.lut);

    size_t gpos = s.find("\"gates\"");
    if (gpos == std::string::npos) {
        fprintf(stderr, "Error: no \"gates\" in %s\n", path.c_str());
        exit(1);
    }
    size_t arr_start = s.find('[', gpos);
    // Check if (L, R) object format or SLP array-of-arrays format
    size_t next_tok = arr_start + 1;
    while (next_tok < s.size() && (s[next_tok] == ' ' || s[next_tok] == '\t' || s[next_tok] == '\n' || s[next_tok] == '\r'))
        ++next_tok;

    if (next_tok < s.size() && s[next_tok] == '{') {
        size_t arr_end = s.find(']', arr_start);
        size_t cur = arr_start + 1;
        while (cur < arr_end) {
            size_t ob = s.find('{', cur);
            if (ob == std::string::npos || ob >= arr_end) break;
            size_t cb = s.find('}', ob);
            if (cb == std::string::npos || cb > arr_end) break;
            uint64_t lv = 0, rv = 0;
            if (parse_uint_after_key(s, ob, cb, "L", lv) &&
                parse_uint_after_key(s, ob, cb, "R", rv)) {
                lc.gates.push_back({lv, rv});
            }
            cur = cb + 1;
        }
    } else {
        // SLP format: [["XOR", a, b], ["AND", a, b], ...]
        // Find matching closing bracket of "gates": [ ... ]
        int depth = 0;
        size_t arr_end = arr_start;
        bool in_str = false;
        for (size_t i = arr_start; i < s.size(); ++i) {
            if (s[i] == '"' && (i == 0 || s[i - 1] != '\\')) in_str = !in_str;
            if (in_str) continue;
            if (s[i] == '[') ++depth;
            else if (s[i] == ']') {
                --depth;
                if (depth == 0) { arr_end = i; break; }
            }
        }
        std::vector<uint64_t> wire_masks;
        std::vector<uint8_t> wire_c1;
        std::vector<int> wire_ad;
        std::vector<uint64_t> wire_tts;
        for (int i = 0; i < 6; ++i) {
            wire_masks.push_back(1ULL << i);
            wire_c1.push_back(0);
            wire_ad.push_back(0);
            uint64_t tt = 0ULL;
            for (int v = 0; v < 64; ++v) if ((v >> i) & 1) tt |= (1ULL << v);
            wire_tts.push_back(tt);
        }
        size_t cur = arr_start + 1;
        while (cur < arr_end) {
            size_t ob = s.find('[', cur);
            if (ob == std::string::npos || ob >= arr_end) break;
            size_t cb = s.find(']', ob);
            if (cb == std::string::npos || cb > arr_end) break;
            std::string entry = s.substr(ob + 1, cb - ob - 1);
            size_t q1 = entry.find('"');
            size_t q2 = entry.find('"', q1 + 1);
            std::string op = entry.substr(q1 + 1, q2 - q1 - 1);
            std::vector<int> args;
            const char* p = entry.c_str() + q2 + 1;
            while (*p) {
                while (*p && (*p < '0' || *p > '9')) ++p;
                if (!*p) break;
                char* ep = nullptr;
                args.push_back((int)strtol(p, &ep, 10));
                p = ep;
            }
            if (op == "XOR") {
                int a = args[0], b = args[1];
                wire_masks.push_back(wire_masks[a] ^ wire_masks[b]);
                wire_c1.push_back(wire_c1[a] ^ wire_c1[b]);
                wire_ad.push_back(std::max(wire_ad[a], wire_ad[b]));
                wire_tts.push_back(wire_tts[a] ^ wire_tts[b]);
            } else if (op == "XNOR") {
                int a = args[0], b = args[1];
                wire_masks.push_back(wire_masks[a] ^ wire_masks[b]);
                wire_c1.push_back(wire_c1[a] ^ wire_c1[b] ^ 1);
                wire_ad.push_back(std::max(wire_ad[a], wire_ad[b]));
                wire_tts.push_back(~(wire_tts[a] ^ wire_tts[b]));
            } else if (op == "NOT") {
                int a = args[0];
                wire_masks.push_back(wire_masks[a]);
                wire_c1.push_back(wire_c1[a] ^ 1);
                wire_ad.push_back(wire_ad[a]);
                wire_tts.push_back(~wire_tts[a]);
            } else if (op == "AND") {
                int a = args[0], b = args[1];
                uint64_t ma = wire_masks[a], mb = wire_masks[b];
                uint8_t ca = wire_c1[a], cb_v = wire_c1[b];
                int and_idx = (int)lc.gates.size();
                lc.gates.push_back({ma, mb});
                int lay = std::max(wire_ad[a], wire_ad[b]) + 1;
                lc.gate_layers.push_back(lay);
                // (lin_a ^ ca) & (lin_b ^ cb) = (lin_a & lin_b) ^ (ca?lin_b:0) ^ (cb?lin_a:0) ^ (ca&cb)
                uint64_t m_new = (1ULL << (6 + and_idx)) ^ (ca ? mb : 0ULL) ^ (cb_v ? ma : 0ULL);
                wire_masks.push_back(m_new);
                wire_c1.push_back(ca & cb_v);
                wire_ad.push_back(lay);
                wire_tts.push_back(wire_tts[a] & wire_tts[b]);
            }
            cur = cb + 1;
        }
        if (lc.lut.empty()) {
            std::vector<int> outputs;
            if (parse_int_array_after_key(s, "outputs", outputs) && outputs.size() == 6) {
                lc.lut.assign(64, 0);
                for (int v = 0; v < 64; ++v) {
                    int y = 0;
                    for (int q = 0; q < 6; ++q) {
                        if ((wire_tts[outputs[q]] >> v) & 1ULL) y |= (1 << q);
                    }
                    lc.lut[v] = y;
                }
            }
        }
    }

    // If LUT wasn't in JSON, compute from SLP outputs if present
    if (lc.lut.empty()) {
        fprintf(stderr, "Error: no \"lut\" array in %s\n", path.c_str());
        exit(1);
    }
    return lc;
}

// ============================================================================
// Mutation Neighborhood, Initialization & SA Engine (matches mc_exact_gpu.cu)
// ============================================================================

static inline uint64_t rand_mask(Xoshiro& rng, const LayerSetup& ls, int j) {
    int n_al = ls.n_allowed[j];
    int max_b = (n_al < 4) ? n_al : 4;
    int nb = 1 + (int)rng.uniform((uint32_t)max_b);
    uint64_t m = 0ULL;
    for (int t = 0; t < nb; ++t) {
        int b = (int)ls.allowed_bits[j][rng.uniform((uint32_t)n_al)];
        m |= (1ULL << b);
    }
    if (m == 0ULL) m = (1ULL << (int)ls.allowed_bits[j][0]);
    return m;
}

static inline float step_inv_temp(float T_chain, uint64_t step, int restart_steps) {
    if (restart_steps <= 0) return 1.0f / T_chain;
    float phase = (float)(step % (uint64_t)restart_steps) / (float)restart_steps;
    float T = T_chain * 1.5f * expf(-1.7917594692f * phase);
    return 1.0f / T;
}

static inline bool propose_move(
    uint64_t* L, uint64_t* R, int K, int n_ext, const LayerSetup& ls, Xoshiro& rng,
    int& out_j1, int& out_j2, uint64_t& oldL1, uint64_t& oldR1,
    uint64_t& oldL2, uint64_t& oldR2)
{
    uint32_t mv = rng.uniform(20u);
    int j1 = (int)rng.uniform((uint32_t)K);
    int j2 = -1;
    oldL1 = L[j1];
    oldR1 = R[j1];
    oldL2 = 0ULL;
    oldR2 = 0ULL;

    uint64_t nL1 = oldL1;
    uint64_t nR1 = oldR1;
    uint64_t nL2 = 0ULL;
    uint64_t nR2 = 0ULL;

    if (mv < 10u) {
        int b = (int)ls.allowed_bits[j1][rng.uniform((uint32_t)ls.n_allowed[j1])];
        if (rng.next64() & 1ULL) nL1 ^= (1ULL << b);
        else                      nR1 ^= (1ULL << b);
    } else if (mv < 14u) {
        int n_al = ls.n_allowed[j1];
        if ((rng.next64() & 1ULL) || n_al < 2) {
            int b1 = (int)ls.allowed_bits[j1][rng.uniform((uint32_t)n_al)];
            int b2 = (int)ls.allowed_bits[j1][rng.uniform((uint32_t)n_al)];
            nL1 ^= (1ULL << b1);
            nR1 ^= (1ULL << b2);
        } else {
            int i1 = (int)rng.uniform((uint32_t)n_al);
            int i2 = (int)rng.uniform((uint32_t)(n_al - 1));
            if (i2 >= i1) ++i2;
            uint64_t tog = (1ULL << (int)ls.allowed_bits[j1][i1]) ^
                           (1ULL << (int)ls.allowed_bits[j1][i2]);
            if (rng.next64() & 1ULL) nL1 ^= tog;
            else                      nR1 ^= tog;
        }
    } else if (mv < 17u) {
        if (K >= 2) {
            j2 = (int)rng.uniform((uint32_t)(K - 1));
            if (j2 >= j1) ++j2;
            oldL2 = L[j2];
            oldR2 = R[j2];
            nL2 = oldL2;
            nR2 = oldR2;
            uint64_t common = ls.allowed_mask[j1] & ls.allowed_mask[j2];
            uint64_t common_nl = common & ~((1ULL << n_ext) - 1ULL);
            if (rng.next64() & 1ULL) {
                uint64_t pool = (common_nl != 0ULL && rng.uniform(4u) < 3u) ? common_nl : common;
                if (pool != 0ULL) {
                    int w = pick_set_bit64(pool, rng);
                    if (rng.next64() & 1ULL) nL1 ^= (1ULL << w); else nR1 ^= (1ULL << w);
                    if (rng.next64() & 1ULL) nL2 ^= (1ULL << w); else nR2 ^= (1ULL << w);
                }
            } else {
                int b1 = (int)ls.allowed_bits[j1][rng.uniform((uint32_t)ls.n_allowed[j1])];
                int b2 = (int)ls.allowed_bits[j2][rng.uniform((uint32_t)ls.n_allowed[j2])];
                if (rng.next64() & 1ULL) nL1 ^= (1ULL << b1); else nR1 ^= (1ULL << b1);
                if (rng.next64() & 1ULL) nL2 ^= (1ULL << b2); else nR2 ^= (1ULL << b2);
            }
        } else {
            int b = (int)ls.allowed_bits[j1][rng.uniform((uint32_t)ls.n_allowed[j1])];
            if (rng.next64() & 1ULL) nL1 ^= (1ULL << b);
            else                      nR1 ^= (1ULL << b);
        }
    } else {
        if (rng.next64() & 1ULL) nL1 = rand_mask(rng, ls, j1);
        else                      nR1 = rand_mask(rng, ls, j1);
    }

    if (nL1 == 0ULL || nR1 == 0ULL || nL1 == nR1) return false;
    if (j2 >= 0 && (nL2 == 0ULL || nR2 == 0ULL || nL2 == nR2)) return false;

    L[j1] = nL1;
    R[j1] = nR1;
    if (j2 >= 0) {
        L[j2] = nL2;
        R[j2] = nR2;
    }
    out_j1 = j1;
    out_j2 = j2;
    return true;
}

static void init_chain_circuit(
    int cid, int N, int P_fixed, int K, const LayerSetup& ls,
    const std::vector<GatePair>& warm, Xoshiro& rng,
    uint64_t* out_L, uint64_t* out_R)
{
    int n_ext = N + P_fixed;
    if (!warm.empty() && (int)warm.size() > P_fixed) {
        int Wsz = (int)warm.size() - P_fixed;
        if (Wsz == K + 1) {
            int drop_idx = cid % (K + 1);
            std::vector<int> o2n(Wsz, -1);
            int cur_j = 0;
            for (int p = 0; p < Wsz; ++p) {
                if (p != drop_idx) o2n[p] = cur_j++;
            }
            for (int old_j = 0; old_j < Wsz; ++old_j) {
                if (old_j == drop_idx) continue;
                int nj = o2n[old_j];
                auto remap = [&](uint64_t mask) -> uint64_t {
                    uint64_t nm = mask & ((1ULL << n_ext) - 1ULL);
                    for (int p = 0; p < old_j; ++p) {
                        if (((mask >> (n_ext + p)) & 1ULL) && o2n[p] >= 0) {
                            nm |= (1ULL << (n_ext + o2n[p]));
                        }
                    }
                    nm &= ls.allowed_mask[nj];
                    if (nm == 0ULL) nm = (1ULL << ls.allowed_bits[nj][0]);
                    return nm;
                };
                out_L[nj] = remap(warm[P_fixed + old_j].L);
                out_R[nj] = remap(warm[P_fixed + old_j].R);
                if (out_L[nj] == out_R[nj]) {
                    int b = ls.allowed_bits[nj][ls.n_allowed[nj] > 1 ? 1 : 0];
                    out_R[nj] ^= (1ULL << b);
                    if (out_R[nj] == 0ULL) out_R[nj] = (1ULL << ls.allowed_bits[nj][0]);
                }
            }
        } else if (Wsz == K) {
            for (int j = 0; j < K; ++j) {
                uint64_t nl = warm[P_fixed + j].L & ls.allowed_mask[j];
                uint64_t nr = warm[P_fixed + j].R & ls.allowed_mask[j];
                if (nl == 0ULL) nl = (1ULL << ls.allowed_bits[j][0]);
                if (nr == 0ULL) nr = (1ULL << ls.allowed_bits[j][0]);
                if (nl == nr) nr ^= (1ULL << ls.allowed_bits[j][ls.n_allowed[j] > 1 ? 1 : 0]);
                if (nr == 0ULL) nr = (1ULL << ls.allowed_bits[j][0]);
                out_L[j] = nl;
                out_R[j] = nr;
            }
            if (cid > 0) {
                int flips = 1 + (int)rng.uniform(2);
                for (int f = 0; f < flips; ++f) {
                    int j = (int)rng.uniform((uint32_t)K);
                    int b = ls.allowed_bits[j][rng.uniform((uint32_t)ls.n_allowed[j])];
                    if (rng.next64() & 1ULL) out_L[j] ^= (1ULL << b);
                    else                     out_R[j] ^= (1ULL << b);
                    if (out_L[j] == 0ULL) out_L[j] = (1ULL << ls.allowed_bits[j][0]);
                    if (out_R[j] == 0ULL || out_R[j] == out_L[j]) {
                        int b2 = ls.allowed_bits[j][ls.n_allowed[j] > 1 ? 1 : 0];
                        out_R[j] ^= (1ULL << b2);
                        if (out_R[j] == 0ULL) out_R[j] = (1ULL << ls.allowed_bits[j][0]);
                    }
                }
            }
        } else {
            // Fallback cold init
            for (int j = 0; j < K; ++j) {
                out_L[j] = rand_mask(rng, ls, j);
                out_R[j] = rand_mask(rng, ls, j);
                if (out_L[j] == out_R[j])
                    out_R[j] ^= (1ULL << ls.allowed_bits[j][ls.n_allowed[j] > 1 ? 1 : 0]);
                if (out_R[j] == 0ULL) out_R[j] = (1ULL << ls.allowed_bits[j][0]);
            }
        }
    } else {
        for (int j = 0; j < K; ++j) {
            out_L[j] = rand_mask(rng, ls, j);
            out_R[j] = rand_mask(rng, ls, j);
            if (out_L[j] == out_R[j]) {
                out_R[j] ^= (1ULL << ls.allowed_bits[j][ls.n_allowed[j] > 1 ? 1 : 0]);
                if (out_R[j] == 0ULL) out_R[j] = (1ULL << ls.allowed_bits[j][0]);
            }
        }
    }
}

struct SARunResult {
    bool solved = false;
    uint64_t evals_used = 0;
    int best_e = INT_MAX;
    int best_rdef = 6;
    int best_wham = 64;
    int solved_ad = -1;
    double elapsed_sec = 0.0;
    std::vector<GatePair> sol_gates;
    std::vector<uint64_t> sol_out_masks;
};

static SARunResult run_sa_seed(
    const Problem6& P, const LayerSetup& ls, const std::vector<GatePair>& warm_gates,
    int K, int n_chains, uint64_t max_evals, int restart_steps,
    int warm_mode, float T_min, float T_max, uint64_t seed, int chunk_steps = 256)
{
    auto t0 = std::chrono::steady_clock::now();
    const int r_weight = 32; // 1 << (6 - 1)
    const float log_T_ratio = logf(T_max / T_min);

    struct Chain {
        uint64_t L[MAXK]{}, R[MAXK]{};
        uint64_t best_L[MAXK]{}, best_R[MAXK]{};
        uint64_t init_L[MAXK]{}, init_R[MAXK]{};
        int cur_e = -1, cur_r = 6, cur_w = 64;
        int best_e = INT_MAX, best_r = 6, best_w = 64;
        uint64_t step = 0;
        float T_chain = 1.0f;
        Xoshiro rng;
    };

    std::vector<Chain> chains(n_chains);
    SARunResult res;
    uint64_t total_evals = 0;

    for (int c = 0; c < n_chains; ++c) {
        Chain& ch = chains[c];
        ch.rng = Xoshiro(seed + (uint64_t)c * 0x9e3779b97f4a7c15ULL + 12345ULL);
        init_chain_circuit(c, P.N, P.P_fixed, K, ls, warm_gates, ch.rng, ch.L, ch.R);
        memcpy(ch.init_L, ch.L, sizeof(uint64_t) * K);
        memcpy(ch.init_R, ch.R, sizeof(uint64_t) * K);
        memcpy(ch.best_L, ch.L, sizeof(uint64_t) * K);
        memcpy(ch.best_R, ch.R, sizeof(uint64_t) * K);
        float frac = (n_chains > 1) ? ((float)c / (float)(n_chains - 1)) : 0.0f;
        ch.T_chain = T_min * expf(log_T_ratio * frac);

        if (total_evals < max_evals) {
            ch.cur_e = eval_64(P, ch.L, ch.R, K, r_weight, ch.cur_r, ch.cur_w);
            ++total_evals;
            ch.best_e = ch.cur_e; ch.best_r = ch.cur_r; ch.best_w = ch.cur_w;
            if (ch.best_e < res.best_e) {
                res.best_e = ch.best_e; res.best_rdef = ch.best_r; res.best_wham = ch.best_w;
            }
            if (ch.cur_e == 0) {
                res.solved = true;
                res.evals_used = total_evals;
                res.sol_gates.resize(P.P_fixed + K);
                for (int j = 0; j < P.P_fixed; ++j) res.sol_gates[j] = P.prefix_gates[j];
                for (int j = 0; j < K; ++j) res.sol_gates[P.P_fixed + j] = {ch.L[j], ch.R[j]};
                break;
            }
        }
    }

    while (!res.solved && total_evals < max_evals) {
        for (int c = 0; c < n_chains && !res.solved && total_evals < max_evals; ++c) {
            Chain& ch = chains[c];
            float invT = step_inv_temp(ch.T_chain, ch.step, restart_steps);
            for (int it = 0; it < chunk_steps && total_evals < max_evals; ++it) {
                if (restart_steps > 0 && ch.step > 0 && (ch.step % (uint64_t)restart_steps) == 0) {
                    if (warm_mode == 2) {
                        memcpy(ch.L, ch.best_L, sizeof(uint64_t) * K);
                        memcpy(ch.R, ch.best_R, sizeof(uint64_t) * K);
                        ch.cur_e = ch.best_e; ch.cur_r = ch.best_r; ch.cur_w = ch.best_w;
                    } else if (warm_mode == 1 && (ch.rng.next64() & 1ULL)) {
                        memcpy(ch.L, ch.init_L, sizeof(uint64_t) * K);
                        memcpy(ch.R, ch.init_R, sizeof(uint64_t) * K);
                        int jp = (int)ch.rng.uniform((uint32_t)K);
                        int bp = (int)ls.allowed_bits[jp][ch.rng.uniform((uint32_t)ls.n_allowed[jp])];
                        if (ch.rng.next64() & 1ULL) ch.L[jp] ^= (1ULL << bp);
                        else                        ch.R[jp] ^= (1ULL << bp);
                        if (ch.L[jp] == 0ULL) ch.L[jp] = (1ULL << ls.allowed_bits[jp][0]);
                        if (ch.R[jp] == 0ULL || ch.R[jp] == ch.L[jp])
                            ch.R[jp] ^= (1ULL << ls.allowed_bits[jp][ls.n_allowed[jp] > 1 ? 1 : 0]);
                        if (ch.R[jp] == 0ULL) ch.R[jp] = (1ULL << ls.allowed_bits[jp][0]);
                        ch.cur_e = eval_64(P, ch.L, ch.R, K, r_weight, ch.cur_r, ch.cur_w);
                        ++total_evals;
                    } else {
                        for (int j = 0; j < K; ++j) {
                            uint64_t nl = rand_mask(ch.rng, ls, j);
                            uint64_t nr = rand_mask(ch.rng, ls, j);
                            if (nl == nr) nr ^= (1ULL << ls.allowed_bits[j][0]);
                            if (nr == 0ULL) nr = (1ULL << ls.allowed_bits[j][ls.n_allowed[j] > 1 ? 1 : 0]);
                            ch.L[j] = nl;
                            ch.R[j] = nr;
                        }
                        ch.cur_e = eval_64(P, ch.L, ch.R, K, r_weight, ch.cur_r, ch.cur_w);
                        ++total_evals;
                    }
                    invT = step_inv_temp(ch.T_chain, ch.step, restart_steps);
                    if (ch.cur_e < ch.best_e) {
                        ch.best_e = ch.cur_e; ch.best_r = ch.cur_r; ch.best_w = ch.cur_w;
                        memcpy(ch.best_L, ch.L, sizeof(uint64_t) * K);
                        memcpy(ch.best_R, ch.R, sizeof(uint64_t) * K);
                    }
                    if (ch.best_e < res.best_e) {
                        res.best_e = ch.best_e; res.best_rdef = ch.best_r; res.best_wham = ch.best_w;
                    }
                    if (ch.cur_e == 0) {
                        res.solved = true;
                        res.evals_used = total_evals;
                        res.sol_gates.resize(P.P_fixed + K);
                        for (int j = 0; j < P.P_fixed; ++j) res.sol_gates[j] = P.prefix_gates[j];
                        for (int j = 0; j < K; ++j) res.sol_gates[P.P_fixed + j] = {ch.L[j], ch.R[j]};
                        break;
                    }
                    if (total_evals >= max_evals) break;
                } else if ((it & 63) == 0) {
                    invT = step_inv_temp(ch.T_chain, ch.step, restart_steps);
                }

                int j1 = -1, j2 = -1;
                uint64_t oldL1 = 0, oldR1 = 0, oldL2 = 0, oldR2 = 0;
                if (propose_move(ch.L, ch.R, K, P.n_ext, ls, ch.rng, j1, j2, oldL1, oldR1, oldL2, oldR2)) {
                    int nr = 0, nw = 0;
                    int ne = eval_64(P, ch.L, ch.R, K, r_weight, nr, nw);
                    ++total_evals;
                    int de = ne - ch.cur_e;
                    if (de <= 0 || ch.rng.u01() < expf(-(float)de * invT)) {
                        ch.cur_e = ne; ch.cur_r = nr; ch.cur_w = nw;
                        if (ne < ch.best_e) {
                            ch.best_e = ne; ch.best_r = nr; ch.best_w = nw;
                            memcpy(ch.best_L, ch.L, sizeof(uint64_t) * K);
                            memcpy(ch.best_R, ch.R, sizeof(uint64_t) * K);
                        }
                        if (ne < res.best_e) {
                            res.best_e = ne; res.best_rdef = nr; res.best_wham = nw;
                        }
                        if (ne == 0) {
                            res.solved = true;
                            res.evals_used = total_evals;
                            res.sol_gates.resize(P.P_fixed + K);
                            for (int j = 0; j < P.P_fixed; ++j) res.sol_gates[j] = P.prefix_gates[j];
                            for (int j = 0; j < K; ++j) res.sol_gates[P.P_fixed + j] = {ch.L[j], ch.R[j]};
                            ++ch.step;
                            break;
                        }
                    } else {
                        ch.L[j1] = oldL1;
                        ch.R[j1] = oldR1;
                        if (j2 >= 0) {
                            ch.L[j2] = oldL2;
                            ch.R[j2] = oldR2;
                        }
                    }
                }
                ++ch.step;
            }
        }
    }

    if (!res.solved) res.evals_used = total_evals;
    if (res.solved) {
        std::vector<uint64_t> fL(res.sol_gates.size()), fR(res.sol_gates.size());
        for (size_t j = 0; j < res.sol_gates.size(); ++j) {
            fL[j] = res.sol_gates[j].L;
            fR[j] = res.sol_gates[j].R;
        }
        Problem6 P_full;
        P_full.init_from_lut(P.name, P.lut, P.M);
        bool ok = extract_and_verify(P_full, fL.data(), fR.data(), (int)res.sol_gates.size(),
                                     res.solved_ad, &res.sol_out_masks);
        if (!ok) {
            fprintf(stderr, "FATAL: solved circuit failed 64/64 verification!\n");
            exit(1);
        }
    }
    auto t1 = std::chrono::steady_clock::now();
    res.elapsed_sec = std::chrono::duration<double>(t1 - t0).count();
    return res;
}

// ============================================================================
// Verification Suite over release_bundle/circuits/*.json + Randomized Self-Test
// ============================================================================

static int run_verify_all(const std::string& circuits_dir) {
    std::vector<std::string> files;
    for (const auto& entry : fs::recursive_directory_iterator(circuits_dir)) {
        if (entry.is_regular_file() && entry.path().extension() == ".json") {
            files.push_back(entry.path().string());
        }
    }
    std::sort(files.begin(), files.end());
    printf("[VERIFY] Found %zu circuit JSONs in %s\n", files.size(), circuits_dir.c_str());

    int n_verified = 0;
    for (const auto& path : files) {
        LoadedCircuit lc = load_circuit_json(path);
        Problem6 P;
        P.init_from_lut(lc.name, lc.lut, 6);
        int K = (int)lc.gates.size();
        std::vector<uint64_t> L(K), R(K);
        for (int j = 0; j < K; ++j) { L[j] = lc.gates[j].L; R[j] = lc.gates[j].R; }

        int r_fast = -1, w_fast = -1, r_ref = -1, w_ref = -1;
        int e_fast = eval_64(P, L.data(), R.data(), K, 32, r_fast, w_fast);
        int e_ref  = eval_reference(P, L.data(), R.data(), K, 32, r_ref, w_ref);
        int ad = -1;
        bool ok = extract_and_verify(P, L.data(), R.data(), K, ad);

        // Also test fixed-prefix split at Layer 1 if >= 6 gates
        int P_split = 0;
        for (int lay : lc.gate_layers) {
            if (lay == 1) ++P_split;
            else break;
        }
        int e_pref = 0, r_pref = 0, w_pref = 0;
        if (P_split > 0 && P_split < K) {
            Problem6 Pp;
            Pp.init_from_lut(lc.name, lc.lut, 6);
            Pp.apply_fixed_prefix(lc.gates, P_split);
            e_pref = eval_64(Pp, L.data() + P_split, R.data() + P_split, K - P_split, 32, r_pref, w_pref);
        }

        if (e_fast != 0 || e_ref != 0 || !ok || e_pref != 0) {
            fprintf(stderr, "FAIL %s: e_fast=%d e_ref=%d ok=%d e_pref=%d\n",
                    path.c_str(), e_fast, e_ref, (int)ok, e_pref);
            return 1;
        }
        printf("  PASS %-42s K=%2d AD=%d (P1=%2d) E=0 exact=64/64\n",
               fs::path(path).filename().string().c_str(), K, ad, P_split);
        ++n_verified;
    }

    // Randomized equivalence test: eval_64 vs eval_reference across 4096 random circuits & prefixes
    Xoshiro rng(987654321ULL);
    LoadedCircuit speedy = load_circuit_json(circuits_dir + "/progression/speedy6_official_17and_ad3_slp.json");
    int rand_checks = 0;
    for (int P_fix : {0, 6, 7}) {
        Problem6 P;
        P.init_from_lut("speedy6", speedy.lut, 6);
        if (P_fix > 0) P.apply_fixed_prefix(speedy.gates, P_fix);
        int K = (P_fix == 0) ? 16 : (16 - P_fix);
        std::vector<int> ls_vec = (P_fix == 0) ? std::vector<int>{7, 6, 3} : std::vector<int>{6, 3};
        if (P_fix == 6) ls_vec = {1, 6, 3};
        LayerSetup ls = build_layers(6, P_fix, K, 0, ls_vec);
        for (int t = 0; t < 1024; ++t) {
            uint64_t L[MAXK]{}, R[MAXK]{};
            init_chain_circuit(t, 6, P_fix, K, ls, speedy.gates, rng, L, R);
            int rf = 0, wf = 0, rr = 0, wr = 0;
            int ef = eval_64(P, L, R, K, 32, rf, wf);
            int er = eval_reference(P, L, R, K, 32, rr, wr);
            if (ef != er || rf != rr || wf != wr) {
                fprintf(stderr, "FAIL randomized RREF check P=%d t=%d: fast=(%d,%d,%d) vs ref=(%d,%d,%d)\n",
                        P_fix, t, ef, rf, wf, er, rr, wr);
                return 1;
            }
            ++rand_checks;
        }
    }
    printf("[VERIFY] ALL %d release_bundle circuits + %d randomized RREF cross-checks PASSED!\n",
           n_verified, rand_checks);
    return 0;
}

// ============================================================================
// CLI Entry Point
// ============================================================================

static std::vector<int> parse_csv_ints(const std::string& s) {
    std::vector<int> out;
    std::stringstream ss(s);
    std::string tok;
    while (std::getline(ss, tok, ',')) {
        if (!tok.empty()) out.push_back(atoi(tok.c_str()));
    }
    return out;
}

int main(int argc, char** argv) {
    if (argc >= 3 && std::string(argv[1]) == "--verify-all-circuits") {
        return run_verify_all(argv[2]);
    }

    // Batch ablation runner mode:
    // --seed-json <path> --k <K> --fixed-prefix <P> --layer-sizes <csv>
    // --arm <cool_no_restart|cool_with_restart|hot_no_restart|hot_with_restart|cold_cool>
    // --n-chains <int> --max-evals <uint64> --restart-steps <int>
    // --seeds <start..end> --threads <int> --out-jsonl <path>
    std::string seed_json;
    int K = -1;
    int fixed_prefix = 0;
    std::vector<int> layer_sizes;
    std::string arm = "cool_no_restart";
    int n_chains = 64;
    uint64_t max_evals = 2000000ULL;
    int restart_steps = 10000;
    int seed_start = 0, seed_end = 19;
    int n_threads = 4;
    int chunk_steps = 256;
    std::string out_jsonl;
    std::string out_sol_json;

    for (int i = 1; i < argc; ++i) {
        std::string a = argv[i];
        auto need = [&](const char* f) -> const char* {
            if (i + 1 >= argc) { fprintf(stderr, "Missing value for %s\n", f); exit(1); }
            return argv[++i];
        };
        if (a == "--seed-json") seed_json = need("--seed-json");
        else if (a == "--k") K = atoi(need("--k"));
        else if (a == "--fixed-prefix") fixed_prefix = atoi(need("--fixed-prefix"));
        else if (a == "--layer-sizes") layer_sizes = parse_csv_ints(need("--layer-sizes"));
        else if (a == "--arm") arm = need("--arm");
        else if (a == "--n-chains") n_chains = atoi(need("--n-chains"));
        else if (a == "--max-evals") max_evals = strtoull(need("--max-evals"), nullptr, 10);
        else if (a == "--restart-steps") restart_steps = atoi(need("--restart-steps"));
        else if (a == "--seed-start") seed_start = atoi(need("--seed-start"));
        else if (a == "--seed-end") seed_end = atoi(need("--seed-end"));
        else if (a == "--threads") n_threads = atoi(need("--threads"));
        else if (a == "--chunk-steps") chunk_steps = atoi(need("--chunk-steps"));
        else if (a == "--out-jsonl") out_jsonl = need("--out-jsonl");
        else if (a == "--out-sol-json") out_sol_json = need("--out-sol-json");
        else { fprintf(stderr, "Unknown flag %s\n", a.c_str()); return 1; }
    }

    if (seed_json.empty() || K <= 0) {
        fprintf(stderr, "Usage: %s --verify-all-circuits <dir> | --seed-json <path> --k <K> ...\n", argv[0]);
        return 1;
    }

    LoadedCircuit lc = load_circuit_json(seed_json);
    Problem6 P;
    P.init_from_lut(lc.name, lc.lut, 6);
    if (fixed_prefix > 0) P.apply_fixed_prefix(lc.gates, fixed_prefix);
    LayerSetup ls = build_layers(6, fixed_prefix, K, 0, layer_sizes);

    float T_min = 0.3f, T_max = 5.0f;
    int warm_mode = 2;
    bool use_warm = true;
    if (arm == "cool_no_restart") {
        T_min = 0.3f; T_max = 5.0f; warm_mode = 2; use_warm = true;
    } else if (arm == "cool_with_restart") {
        T_min = 0.3f; T_max = 5.0f; warm_mode = 1; use_warm = true;
    } else if (arm == "hot_no_restart") {
        T_min = 1.0f; T_max = 20.0f; warm_mode = 2; use_warm = true;
    } else if (arm == "hot_with_restart") {
        T_min = 1.0f; T_max = 20.0f; warm_mode = 1; use_warm = true;
    } else if (arm == "cold_cool") {
        T_min = 0.3f; T_max = 5.0f; warm_mode = 2; use_warm = false;
    } else {
        fprintf(stderr, "Unknown --arm %s\n", arm.c_str());
        return 1;
    }

    std::vector<GatePair> empty_warm;
    const std::vector<GatePair>& warm_ref = use_warm ? lc.gates : empty_warm;

    int total_seeds = seed_end - seed_start + 1;
    std::vector<SARunResult> results(total_seeds);
    std::atomic<int> next_idx{0};
    int workers = std::max(1, std::min(n_threads, total_seeds));

    std::vector<std::thread> threads;
    for (int t = 0; t < workers; ++t) {
        threads.emplace_back([&]() {
            while (true) {
                int idx = next_idx.fetch_add(1);
                if (idx >= total_seeds) break;
                int s = seed_start + idx;
                uint64_t rng_seed = 20261225ULL + (uint64_t)s * 1000003ULL;
                results[idx] = run_sa_seed(
                    P, ls, warm_ref, K, n_chains, max_evals, restart_steps,
                    warm_mode, T_min, T_max, rng_seed, chunk_steps);
            }
        });
    }
    for (auto& th : threads) th.join();

    int n_solved = 0;
    for (int idx = 0; idx < total_seeds; ++idx) {
        if (results[idx].solved) ++n_solved;
    }

    if (!out_sol_json.empty()) {
        for (int idx = 0; idx < total_seeds; ++idx) {
            if (results[idx].solved) {
                std::ofstream f(out_sol_json);
                f << "{\n  \"problem\": \"Custom6\",\n  \"n_inputs\": 6,\n  \"n_outputs\": 6,\n"
                  << "  \"and_count\": " << results[idx].sol_gates.size() << ",\n"
                  << "  \"and_depth\": " << results[idx].solved_ad << ",\n"
                  << "  \"gates\": [\n";
                for (size_t j = 0; j < results[idx].sol_gates.size(); ++j) {
                    f << "    {\"L\": " << results[idx].sol_gates[j].L
                      << ", \"R\": " << results[idx].sol_gates[j].R << "}"
                      << (j + 1 < results[idx].sol_gates.size() ? "," : "") << "\n";
                }
                f << "  ],\n  \"output_masks\": [";
                for (size_t q = 0; q < results[idx].sol_out_masks.size(); ++q) {
                    f << results[idx].sol_out_masks[q]
                      << (q + 1 < results[idx].sol_out_masks.size() ? ", " : "");
                }
                f << "],\n  \"lut\": [";
                for (size_t i = 0; i < lc.lut.size(); ++i) {
                    f << lc.lut[i] << (i + 1 < lc.lut.size() ? ", " : "");
                }
                f << "]\n}\n";
                break;
            }
        }
    }

    std::ostream* out = &std::cout;
    std::ofstream fout;
    if (!out_jsonl.empty()) {
        fout.open(out_jsonl);
        out = &fout;
    }
    for (int idx = 0; idx < total_seeds; ++idx) {
        int s = seed_start + idx;
        const auto& r = results[idx];
        *out << "{\"arm\":\"" << arm << "\",\"seed\":" << s
             << ",\"solved\":" << (r.solved ? 1 : 0)
             << ",\"evals\":" << r.evals_used
             << ",\"best_e\":" << r.best_e
             << ",\"best_rdef\":" << r.best_rdef
             << ",\"best_wham\":" << r.best_wham
             << ",\"elapsed_sec\":" << std::fixed << std::setprecision(4) << r.elapsed_sec
             << "}\n";
    }
    if (!out_jsonl.empty()) {
        printf("[BATCH] arm=%-18s solved=%d/%d max_evals=%llu\n",
               arm.c_str(), n_solved, total_seeds, (unsigned long long)max_evals);
        fflush(stdout);
    }
    return 0;
}
