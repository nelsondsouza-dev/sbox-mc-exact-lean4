// Track L2 (MC-Exact) High-Throughput NVIDIA A100 (sm_80) CUDA Engine
// Exact GF(2) incremental RREF + tt_popcnt smooth energy matching mc_exact_v3.cpp.
// Supports:
//   N=6  (kernel_64):        Dillon6, M3, P3, FullMul3, Custom6
//   N=8  (kernel_256):       M4, Mul4, FullMul4, P4, Custom8
//   N=10 (kernel_1024_warp): Mul5, M5
// Compile on A100:
//   nvcc -O3 -std=c++17 -arch=sm_80 mc_exact_gpu.cu -o mc_exact_gpu

#include <cuda_runtime.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <limits.h>

#include <algorithm>
#include <chrono>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <numeric>
#include <sstream>
#include <string>
#include <vector>

static constexpr int MAXN = 10;
static constexpr int MAXM = 9;
static constexpr int MAXK = 16;
static constexpr int MAX_FIXED = 32;
static constexpr int MAX_FIXED_EXT = MAXN + MAX_FIXED;          // 42
static constexpr int MAX_WIRES = MAXN + MAX_FIXED + MAXK;       // 58 <= 64

static constexpr int BLOCK_64   = 128;
static constexpr int BLOCK_256  = 64;
static constexpr int WARPS_1024 = 4;
static constexpr int BLOCK_1024 = WARPS_1024 * 32; // 128

#define CUDA_CHECK(call)                                                       \
    do {                                                                       \
        cudaError_t err__ = (call);                                            \
        if (err__ != cudaSuccess) {                                            \
            fprintf(stderr, "CUDA error %s:%d: %s\n", __FILE__, __LINE__,      \
                    cudaGetErrorString(err__));                                \
            exit(1);                                                           \
        }                                                                      \
    } while (0)

// ============================================================================
// Device Constants
// ============================================================================

__constant__ uint64_t c_allowed_mask[MAXK];
__constant__ uint8_t  c_allowed_bits[MAXK][MAX_WIRES];
__constant__ int      c_n_allowed[MAXK];

// N = 6 constants (inputs + fixed prefix wires)
__constant__ uint64_t c_X6[MAX_FIXED_EXT];
__constant__ uint64_t c_AX6[1 + MAX_FIXED_EXT];
__constant__ int      c_AXpiv6[1 + MAX_FIXED_EXT];
__constant__ uint64_t c_Y6_red[MAXM];
__constant__ int      c_n_ext6;
__constant__ int      c_ax_nb6;

// N = 8 constants (inputs + fixed prefix wires)
__constant__ uint64_t c_X8[MAX_FIXED_EXT][4];
__constant__ uint64_t c_AX8[1 + MAX_FIXED_EXT][4];
__constant__ int      c_AXpiv8[1 + MAX_FIXED_EXT];
__constant__ uint64_t c_Y8_red[MAXM][4];
__constant__ int      c_n_ext8;
__constant__ int      c_ax_nb8;

// N = 10 uniform pivots (truth tables are loaded into __shared__ per block)
__constant__ int      c_AXpiv10[11];

// ============================================================================
// Device RNG & Bit Utilities
// ============================================================================

__device__ __forceinline__ uint64_t rotl64(uint64_t x, int k) {
    return (x << k) | (x >> (64 - k));
}

__device__ __forceinline__ uint64_t xoshiro_next64(uint64_t s[4]) {
    uint64_t r = rotl64(s[0] + s[3], 23) + s[0];
    uint64_t t = s[1] << 17;
    s[2] ^= s[0];
    s[3] ^= s[1];
    s[1] ^= s[2];
    s[0] ^= s[3];
    s[2] ^= t;
    s[3] = rotl64(s[3], 45);
    return r;
}

__device__ __forceinline__ uint32_t rng_uniform(uint64_t s[4], uint32_t n) {
    uint64_t r = xoshiro_next64(s);
    return __umulhi((uint32_t)(r >> 32), n);
}

__device__ __forceinline__ float rng_u01(uint64_t s[4]) {
    uint64_t r = xoshiro_next64(s);
    return (float)(r >> 40) * (1.0f / 16777216.0f);
}

__device__ __forceinline__ int pick_set_bit64(uint64_t mask, uint64_t s[4]) {
    int cnt = __popcll((long long)mask);
    int k = (int)rng_uniform(s, (uint32_t)cnt);
    while (k > 0) {
        mask &= (mask - 1ULL);
        --k;
    }
    return __ffsll((long long)mask) - 1;
}

__device__ __forceinline__ uint64_t rand_mask_dev(uint64_t s[4], int j) {
    int n_al = c_n_allowed[j];
    int max_b = (n_al < 4) ? n_al : 4;
    int nb = 1 + (int)rng_uniform(s, (uint32_t)max_b);
    uint64_t m = 0ULL;
    for (int t = 0; t < nb; ++t) {
        int b = (int)c_allowed_bits[j][rng_uniform(s, (uint32_t)n_al)];
        m |= (1ULL << b);
    }
    if (m == 0ULL) {
        m = (1ULL << (int)c_allowed_bits[j][0]);
    }
    return m;
}

__device__ __forceinline__ float step_inv_temp(float T_chain, uint64_t step, int restart_steps) {
    if (restart_steps <= 0) return 1.0f / T_chain;
    float phase = (float)(step % (uint64_t)restart_steps) / (float)restart_steps;
    // Smoothly cool from 1.5 * T_chain down to 0.25 * T_chain over each restart window
    float T = T_chain * 1.5f * expf(-1.7917594692f * phase);
    return 1.0f / T;
}

// Propose move into shared L/R arrays; returns true if legal (nonzero & L!=R),
// else restores modified gates and returns false.
template <int STRIDE>
__device__ __forceinline__ bool propose_move_shared(
    uint64_t* s_L, uint64_t* s_R, int tid, int K, int n_ext, uint64_t s[4],
    int& out_j1, int& out_j2, uint64_t& oldL1, uint64_t& oldR1,
    uint64_t& oldL2, uint64_t& oldR2)
{
    uint32_t mv = rng_uniform(s, 20u);
    int j1 = (int)rng_uniform(s, (uint32_t)K);
    int j2 = -1;
    oldL1 = s_L[j1 * STRIDE + tid];
    oldR1 = s_R[j1 * STRIDE + tid];
    oldL2 = 0ULL;
    oldR2 = 0ULL;

    uint64_t nL1 = oldL1;
    uint64_t nR1 = oldR1;
    uint64_t nL2 = 0ULL;
    uint64_t nR2 = 0ULL;

    if (mv < 10u) {
        // 50%: single-bit flip in L[j1] or R[j1]
        int b = (int)c_allowed_bits[j1][rng_uniform(s, (uint32_t)c_n_allowed[j1])];
        if (xoshiro_next64(s) & 1ULL) nL1 ^= (1ULL << b);
        else                         nR1 ^= (1ULL << b);
    } else if (mv < 14u) {
        // 20%: coupled 2-bit toggle/swap in same gate
        int n_al = c_n_allowed[j1];
        if ((xoshiro_next64(s) & 1ULL) || n_al < 2) {
            int b1 = (int)c_allowed_bits[j1][rng_uniform(s, (uint32_t)n_al)];
            int b2 = (int)c_allowed_bits[j1][rng_uniform(s, (uint32_t)n_al)];
            nL1 ^= (1ULL << b1);
            nR1 ^= (1ULL << b2);
        } else {
            int i1 = (int)rng_uniform(s, (uint32_t)n_al);
            int i2 = (int)rng_uniform(s, (uint32_t)(n_al - 1));
            if (i2 >= i1) ++i2;
            uint64_t tog = (1ULL << (int)c_allowed_bits[j1][i1]) ^
                           (1ULL << (int)c_allowed_bits[j1][i2]);
            if (xoshiro_next64(s) & 1ULL) nL1 ^= tog;
            else                         nR1 ^= tog;
        }
    } else if (mv < 17u) {
        // 15%: coupled 2-gate move
        if (K >= 2) {
            j2 = (int)rng_uniform(s, (uint32_t)(K - 1));
            if (j2 >= j1) ++j2;
            oldL2 = s_L[j2 * STRIDE + tid];
            oldR2 = s_R[j2 * STRIDE + tid];
            nL2 = oldL2;
            nR2 = oldR2;
            uint64_t common = c_allowed_mask[j1] & c_allowed_mask[j2];
            uint64_t common_nl = common & ~((1ULL << n_ext) - 1ULL);
            if (xoshiro_next64(s) & 1ULL) {
                uint64_t pool = (common_nl != 0ULL && rng_uniform(s, 4u) < 3u) ? common_nl : common;
                if (pool != 0ULL) {
                    int w = pick_set_bit64(pool, s);
                    if (xoshiro_next64(s) & 1ULL) nL1 ^= (1ULL << w); else nR1 ^= (1ULL << w);
                    if (xoshiro_next64(s) & 1ULL) nL2 ^= (1ULL << w); else nR2 ^= (1ULL << w);
                }
            } else {
                int b1 = (int)c_allowed_bits[j1][rng_uniform(s, (uint32_t)c_n_allowed[j1])];
                int b2 = (int)c_allowed_bits[j2][rng_uniform(s, (uint32_t)c_n_allowed[j2])];
                if (xoshiro_next64(s) & 1ULL) nL1 ^= (1ULL << b1); else nR1 ^= (1ULL << b1);
                if (xoshiro_next64(s) & 1ULL) nL2 ^= (1ULL << b2); else nR2 ^= (1ULL << b2);
            }
        } else {
            int b = (int)c_allowed_bits[j1][rng_uniform(s, (uint32_t)c_n_allowed[j1])];
            if (xoshiro_next64(s) & 1ULL) nL1 ^= (1ULL << b);
            else                         nR1 ^= (1ULL << b);
        }
    } else {
        // 15%: full resample of L[j1] or R[j1]
        if (xoshiro_next64(s) & 1ULL) nL1 = rand_mask_dev(s, j1);
        else                         nR1 = rand_mask_dev(s, j1);
    }

    if (nL1 == 0ULL || nR1 == 0ULL || nL1 == nR1) return false;
    if (j2 >= 0 && (nL2 == 0ULL || nR2 == 0ULL || nL2 == nR2)) return false;

    s_L[j1 * STRIDE + tid] = nL1;
    s_R[j1 * STRIDE + tid] = nR1;
    if (j2 >= 0) {
        s_L[j2 * STRIDE + tid] = nL2;
        s_R[j2 * STRIDE + tid] = nR2;
    }
    out_j1 = j1;
    out_j2 = j2;
    return true;
}

__device__ __forceinline__ uint64_t pack_best(int e, int r, int w) {
    return ((uint64_t)(uint32_t)e << 32) |
           ((uint64_t)(uint32_t)r << 16) |
           (uint64_t)(uint32_t)w;
}

// ============================================================================
// Kernel 1: N = 6 (64-bit truth tables, 1 thread per chain)
// ============================================================================

__device__ __forceinline__ int first_bit64(uint64_t v) {
    return (v == 0ULL) ? -1 : (__ffsll((long long)v) - 1);
}

__device__ __forceinline__ int eval_64(
    const uint64_t* s_L, const uint64_t* s_R, uint64_t* s_tt, int tid,
    int K, int M, int r_weight, int& out_rdef, int& out_wt)
{
    uint64_t basis[MAXK];
    int piv[MAXK];
    int nb = 0;
    int n_ext = c_n_ext6;
    int ax_nb = c_ax_nb6;

    for (int j = 0; j < K; ++j) {
        uint64_t lm = s_L[j * BLOCK_64 + tid];
        uint64_t rm = s_R[j * BLOCK_64 + tid];
        uint64_t lv = 0ULL, rv = 0ULL;
        for (int i = 0; i < n_ext; ++i) {
            uint64_t xi = c_X6[i];
            if ((lm >> i) & 1ULL) lv ^= xi;
            if ((rm >> i) & 1ULL) rv ^= xi;
        }
        for (int p = 0; p < j; ++p) {
            uint64_t tp = s_tt[p * BLOCK_64 + tid];
            if ((lm >> (n_ext + p)) & 1ULL) lv ^= tp;
            if ((rm >> (n_ext + p)) & 1ULL) rv ^= tp;
        }
        uint64_t cur = lv & rv;
        s_tt[j * BLOCK_64 + tid] = cur;

        for (int b = 0; b < ax_nb; ++b) {
            if ((cur >> c_AXpiv6[b]) & 1ULL) cur ^= c_AX6[b];
        }
        #pragma unroll
        for (int b = 0; b < MAXK; ++b) {
            if (b < nb && ((cur >> piv[b]) & 1ULL)) cur ^= basis[b];
        }
        int p = first_bit64(cur);
        if (p >= 0) {
            #pragma unroll
            for (int b = 0; b < MAXK; ++b) {
                if (b < nb && ((basis[b] >> p) & 1ULL)) basis[b] ^= cur;
                if (b == nb) {
                    basis[b] = cur;
                    piv[b] = p;
                }
            }
            ++nb;
        }
    }

    int wt = 0;
    int nz = 0;
    for (int q = 0; q < M; ++q) {
        uint64_t r = c_Y6_red[q];
        #pragma unroll
        for (int b = 0; b < MAXK; ++b) {
            if (b < nb && ((r >> piv[b]) & 1ULL)) r ^= basis[b];
        }
        int w = __popcll((long long)r);
        wt += w;
        if (w > 0) {
            s_tt[nz * BLOCK_64 + tid] = r;
            ++nz;
        }
    }

    int rdef = 0;
    for (int i = 0; i < nz; ++i) {
        uint64_t ri = s_tt[i * BLOCK_64 + tid];
        int p = first_bit64(ri);
        if (p < 0) continue;
        ++rdef;
        for (int j = i + 1; j < nz; ++j) {
            uint64_t rj = s_tt[j * BLOCK_64 + tid];
            if ((rj >> p) & 1ULL) s_tt[j * BLOCK_64 + tid] = rj ^ ri;
        }
    }

    out_rdef = rdef;
    out_wt = wt;
    return rdef * r_weight + wt;
}

__global__ void kernel_64(
    int n_chains, int K, int M, int r_weight, int steps_per_chunk, int restart_steps,
    int warm_mode, float T_min, float log_T_ratio, bool bench_mode,
    uint64_t* d_L, uint64_t* d_R, uint64_t* d_best_L, uint64_t* d_best_R,
    const uint64_t* d_init_L, const uint64_t* d_init_R,
    int* d_cur_e, int* d_cur_r, int* d_cur_w,
    int* d_best_e, int* d_best_r, int* d_best_w,
    uint64_t* d_rng, uint64_t* d_step,
    int* d_found_flag, uint64_t* d_sol_L, uint64_t* d_sol_R,
    unsigned long long* d_global_best_packed, unsigned long long* d_total_evals)
{
    __shared__ uint64_t s_L[MAXK * BLOCK_64];
    __shared__ uint64_t s_R[MAXK * BLOCK_64];
    __shared__ uint64_t s_tt[MAXK * BLOCK_64];

    int tid = threadIdx.x;
    int cid = blockIdx.x * BLOCK_64 + tid;
    if (cid >= n_chains) return;

    uint64_t rng[4];
    for (int i = 0; i < 4; ++i) rng[i] = d_rng[(size_t)cid * 4 + i];
    for (int j = 0; j < K; ++j) {
        s_L[j * BLOCK_64 + tid] = d_L[(size_t)cid * MAXK + j];
        s_R[j * BLOCK_64 + tid] = d_R[(size_t)cid * MAXK + j];
    }

    int cur_e = d_cur_e[cid];
    int cur_r = d_cur_r[cid];
    int cur_w = d_cur_w[cid];
    int best_e = d_best_e[cid];
    int best_r = d_best_r[cid];
    int best_w = d_best_w[cid];
    uint64_t step = d_step[cid];

    float frac = (n_chains > 1) ? ((float)cid / (float)(n_chains - 1)) : 0.0f;
    float T_chain = T_min * expf(log_T_ratio * frac);
    float invT = step_inv_temp(T_chain, step, restart_steps);
    unsigned long long local_evals = 0ULL;

    bool already_solved = false;
    if (cur_e < 0) {
        cur_e = eval_64(s_L, s_R, s_tt, tid, K, M, r_weight, cur_r, cur_w);
        ++local_evals;
        if (cur_e < best_e) {
            best_e = cur_e; best_r = cur_r; best_w = cur_w;
            for (int j = 0; j < K; ++j) {
                d_best_L[(size_t)cid * MAXK + j] = s_L[j * BLOCK_64 + tid];
                d_best_R[(size_t)cid * MAXK + j] = s_R[j * BLOCK_64 + tid];
            }
        }
        if (!bench_mode && cur_e == 0) {
            if (atomicCAS(d_found_flag, 0, 1) == 0) {
                for (int j = 0; j < K; ++j) {
                    d_sol_L[j] = s_L[j * BLOCK_64 + tid];
                    d_sol_R[j] = s_R[j * BLOCK_64 + tid];
                }
            }
            already_solved = true;
            step = 1;
        }
    }

    int n_ext = c_n_ext6;
    for (int it = 0; !already_solved && it < steps_per_chunk; ++it) {
        if (!bench_mode && (it & 255) == 0) {
            if (*(volatile int*)d_found_flag != 0) break;
        }
        if (restart_steps > 0 && step > 0 && (step % (uint64_t)restart_steps) == 0) {
            if (warm_mode == 2) {
                for (int j = 0; j < K; ++j) {
                    s_L[j * BLOCK_64 + tid] = d_best_L[(size_t)cid * MAXK + j];
                    s_R[j * BLOCK_64 + tid] = d_best_R[(size_t)cid * MAXK + j];
                }
                cur_e = best_e; cur_r = best_r; cur_w = best_w;
            } else if (warm_mode == 1 && (xoshiro_next64(rng) & 1ULL)) {
                for (int j = 0; j < K; ++j) {
                    s_L[j * BLOCK_64 + tid] = d_init_L[(size_t)cid * MAXK + j];
                    s_R[j * BLOCK_64 + tid] = d_init_R[(size_t)cid * MAXK + j];
                }
                int jp = (int)rng_uniform(rng, (uint32_t)K);
                int bp = (int)c_allowed_bits[jp][rng_uniform(rng, (uint32_t)c_n_allowed[jp])];
                if (xoshiro_next64(rng) & 1ULL) s_L[jp * BLOCK_64 + tid] ^= (1ULL << bp);
                else                           s_R[jp * BLOCK_64 + tid] ^= (1ULL << bp);
                if (s_L[jp * BLOCK_64 + tid] == 0ULL) s_L[jp * BLOCK_64 + tid] = (1ULL << c_allowed_bits[jp][0]);
                if (s_R[jp * BLOCK_64 + tid] == 0ULL || s_R[jp * BLOCK_64 + tid] == s_L[jp * BLOCK_64 + tid])
                    s_R[jp * BLOCK_64 + tid] ^= (1ULL << c_allowed_bits[jp][c_n_allowed[jp] > 1 ? 1 : 0]);
                if (s_R[jp * BLOCK_64 + tid] == 0ULL) s_R[jp * BLOCK_64 + tid] = (1ULL << c_allowed_bits[jp][0]);
                cur_e = eval_64(s_L, s_R, s_tt, tid, K, M, r_weight, cur_r, cur_w);
                ++local_evals;
            } else {
                for (int j = 0; j < K; ++j) {
                    uint64_t nl = rand_mask_dev(rng, j);
                    uint64_t nr = rand_mask_dev(rng, j);
                    if (nl == nr) nr ^= (1ULL << c_allowed_bits[j][0]);
                    if (nr == 0ULL) nr = (1ULL << c_allowed_bits[j][c_n_allowed[j] > 1 ? 1 : 0]);
                    s_L[j * BLOCK_64 + tid] = nl;
                    s_R[j * BLOCK_64 + tid] = nr;
                }
                cur_e = eval_64(s_L, s_R, s_tt, tid, K, M, r_weight, cur_r, cur_w);
                ++local_evals;
            }
            invT = step_inv_temp(T_chain, step, restart_steps);
        } else if ((it & 63) == 0) {
            invT = step_inv_temp(T_chain, step, restart_steps);
        }

        int j1, j2;
        uint64_t oldL1, oldR1, oldL2, oldR2;
        if (propose_move_shared<BLOCK_64>(s_L, s_R, tid, K, n_ext, rng, j1, j2, oldL1, oldR1, oldL2, oldR2)) {
            int nr, nw;
            int ne = eval_64(s_L, s_R, s_tt, tid, K, M, r_weight, nr, nw);
            ++local_evals;
            int de = ne - cur_e;
            if (de <= 0 || rng_u01(rng) < expf(-(float)de * invT)) {
                cur_e = ne; cur_r = nr; cur_w = nw;
                if (ne < best_e) {
                    best_e = ne; best_r = nr; best_w = nw;
                    for (int j = 0; j < K; ++j) {
                        d_best_L[(size_t)cid * MAXK + j] = s_L[j * BLOCK_64 + tid];
                        d_best_R[(size_t)cid * MAXK + j] = s_R[j * BLOCK_64 + tid];
                    }
                }
                if (!bench_mode && ne == 0) {
                    if (atomicCAS(d_found_flag, 0, 1) == 0) {
                        for (int j = 0; j < K; ++j) {
                            d_sol_L[j] = s_L[j * BLOCK_64 + tid];
                            d_sol_R[j] = s_R[j * BLOCK_64 + tid];
                        }
                    }
                    ++step;
                    break;
                }
            } else {
                s_L[j1 * BLOCK_64 + tid] = oldL1;
                s_R[j1 * BLOCK_64 + tid] = oldR1;
                if (j2 >= 0) {
                    s_L[j2 * BLOCK_64 + tid] = oldL2;
                    s_R[j2 * BLOCK_64 + tid] = oldR2;
                }
            }
        }
        ++step;
    }

    for (int i = 0; i < 4; ++i) d_rng[(size_t)cid * 4 + i] = rng[i];
    for (int j = 0; j < K; ++j) {
        d_L[(size_t)cid * MAXK + j] = s_L[j * BLOCK_64 + tid];
        d_R[(size_t)cid * MAXK + j] = s_R[j * BLOCK_64 + tid];
    }
    d_cur_e[cid] = cur_e; d_cur_r[cid] = cur_r; d_cur_w[cid] = cur_w;
    d_best_e[cid] = best_e; d_best_r[cid] = best_r; d_best_w[cid] = best_w;
    d_step[cid] = step;

    atomicMin(d_global_best_packed, (unsigned long long)pack_best(best_e, best_r, best_w));
    atomicAdd(d_total_evals, local_evals);
}

// ============================================================================
// Kernel 2: N = 8 (256-bit truth tables, 1 thread per chain)
// ============================================================================

__device__ __forceinline__ int first_bit256(uint64_t w0, uint64_t w1, uint64_t w2, uint64_t w3) {
    if (w0) return __ffsll((long long)w0) - 1;
    if (w1) return 64 + __ffsll((long long)w1) - 1;
    if (w2) return 128 + __ffsll((long long)w2) - 1;
    if (w3) return 192 + __ffsll((long long)w3) - 1;
    return -1;
}

__device__ __forceinline__ bool test_bit256(uint64_t w0, uint64_t w1, uint64_t w2, uint64_t w3, int p) {
    int word = p >> 6;
    int bit  = p & 63;
    uint64_t w = (word == 0) ? w0 : ((word == 1) ? w1 : ((word == 2) ? w2 : w3));
    return ((w >> bit) & 1ULL) != 0ULL;
}

__device__ __forceinline__ int eval_256(
    const uint64_t* s_L, const uint64_t* s_R, uint64_t* s_tt, int tid,
    int K, int M, int r_weight, int& out_rdef, int& out_wt)
{
    uint64_t b0[MAXK], b1[MAXK], b2[MAXK], b3[MAXK];
    int piv[MAXK];
    int nb = 0;
    int n_ext = c_n_ext8;
    int ax_nb = c_ax_nb8;

    for (int j = 0; j < K; ++j) {
        uint64_t lm = s_L[j * BLOCK_256 + tid];
        uint64_t rm = s_R[j * BLOCK_256 + tid];
        uint64_t l0 = 0ULL, l1 = 0ULL, l2 = 0ULL, l3 = 0ULL;
        uint64_t r0 = 0ULL, r1 = 0ULL, r2 = 0ULL, r3 = 0ULL;

        for (int i = 0; i < n_ext; ++i) {
            if ((lm >> i) & 1ULL) {
                l0 ^= c_X8[i][0]; l1 ^= c_X8[i][1]; l2 ^= c_X8[i][2]; l3 ^= c_X8[i][3];
            }
            if ((rm >> i) & 1ULL) {
                r0 ^= c_X8[i][0]; r1 ^= c_X8[i][1]; r2 ^= c_X8[i][2]; r3 ^= c_X8[i][3];
            }
        }
        for (int p = 0; p < j; ++p) {
            uint64_t t0 = s_tt[(p * 4 + 0) * BLOCK_256 + tid];
            uint64_t t1 = s_tt[(p * 4 + 1) * BLOCK_256 + tid];
            uint64_t t2 = s_tt[(p * 4 + 2) * BLOCK_256 + tid];
            uint64_t t3 = s_tt[(p * 4 + 3) * BLOCK_256 + tid];
            if ((lm >> (n_ext + p)) & 1ULL) { l0 ^= t0; l1 ^= t1; l2 ^= t2; l3 ^= t3; }
            if ((rm >> (n_ext + p)) & 1ULL) { r0 ^= t0; r1 ^= t1; r2 ^= t2; r3 ^= t3; }
        }
        uint64_t c0 = l0 & r0, c1 = l1 & r1, c2 = l2 & r2, c3 = l3 & r3;
        s_tt[(j * 4 + 0) * BLOCK_256 + tid] = c0;
        s_tt[(j * 4 + 1) * BLOCK_256 + tid] = c1;
        s_tt[(j * 4 + 2) * BLOCK_256 + tid] = c2;
        s_tt[(j * 4 + 3) * BLOCK_256 + tid] = c3;

        for (int b = 0; b < ax_nb; ++b) {
            if (test_bit256(c0, c1, c2, c3, c_AXpiv8[b])) {
                c0 ^= c_AX8[b][0]; c1 ^= c_AX8[b][1]; c2 ^= c_AX8[b][2]; c3 ^= c_AX8[b][3];
            }
        }
        #pragma unroll
        for (int b = 0; b < MAXK; ++b) {
            if (b < nb && test_bit256(c0, c1, c2, c3, piv[b])) {
                c0 ^= b0[b]; c1 ^= b1[b]; c2 ^= b2[b]; c3 ^= b3[b];
            }
        }
        int p = first_bit256(c0, c1, c2, c3);
        if (p >= 0) {
            #pragma unroll
            for (int b = 0; b < MAXK; ++b) {
                if (b < nb && test_bit256(b0[b], b1[b], b2[b], b3[b], p)) {
                    b0[b] ^= c0; b1[b] ^= c1; b2[b] ^= c2; b3[b] ^= c3;
                }
                if (b == nb) {
                    b0[b] = c0; b1[b] = c1; b2[b] = c2; b3[b] = c3;
                    piv[b] = p;
                }
            }
            ++nb;
        }
    }

    int wt = 0;
    int nz = 0;
    for (int q = 0; q < M; ++q) {
        uint64_t r0 = c_Y8_red[q][0], r1 = c_Y8_red[q][1];
        uint64_t r2 = c_Y8_red[q][2], r3 = c_Y8_red[q][3];
        #pragma unroll
        for (int b = 0; b < MAXK; ++b) {
            if (b < nb && test_bit256(r0, r1, r2, r3, piv[b])) {
                r0 ^= b0[b]; r1 ^= b1[b]; r2 ^= b2[b]; r3 ^= b3[b];
            }
        }
        int w = __popcll((long long)r0) + __popcll((long long)r1) +
                __popcll((long long)r2) + __popcll((long long)r3);
        wt += w;
        if (w > 0) {
            s_tt[(nz * 4 + 0) * BLOCK_256 + tid] = r0;
            s_tt[(nz * 4 + 1) * BLOCK_256 + tid] = r1;
            s_tt[(nz * 4 + 2) * BLOCK_256 + tid] = r2;
            s_tt[(nz * 4 + 3) * BLOCK_256 + tid] = r3;
            ++nz;
        }
    }

    int rdef = 0;
    for (int i = 0; i < nz; ++i) {
        uint64_t i0 = s_tt[(i * 4 + 0) * BLOCK_256 + tid];
        uint64_t i1 = s_tt[(i * 4 + 1) * BLOCK_256 + tid];
        uint64_t i2 = s_tt[(i * 4 + 2) * BLOCK_256 + tid];
        uint64_t i3 = s_tt[(i * 4 + 3) * BLOCK_256 + tid];
        int p = first_bit256(i0, i1, i2, i3);
        if (p < 0) continue;
        ++rdef;
        for (int j = i + 1; j < nz; ++j) {
            uint64_t j0 = s_tt[(j * 4 + 0) * BLOCK_256 + tid];
            uint64_t j1 = s_tt[(j * 4 + 1) * BLOCK_256 + tid];
            uint64_t j2 = s_tt[(j * 4 + 2) * BLOCK_256 + tid];
            uint64_t j3 = s_tt[(j * 4 + 3) * BLOCK_256 + tid];
            if (test_bit256(j0, j1, j2, j3, p)) {
                s_tt[(j * 4 + 0) * BLOCK_256 + tid] = j0 ^ i0;
                s_tt[(j * 4 + 1) * BLOCK_256 + tid] = j1 ^ i1;
                s_tt[(j * 4 + 2) * BLOCK_256 + tid] = j2 ^ i2;
                s_tt[(j * 4 + 3) * BLOCK_256 + tid] = j3 ^ i3;
            }
        }
    }

    out_rdef = rdef;
    out_wt = wt;
    return rdef * r_weight + wt;
}

__global__ void kernel_256(
    int n_chains, int K, int M, int r_weight, int steps_per_chunk, int restart_steps,
    int warm_mode, float T_min, float log_T_ratio, bool bench_mode,
    uint64_t* d_L, uint64_t* d_R, uint64_t* d_best_L, uint64_t* d_best_R,
    const uint64_t* d_init_L, const uint64_t* d_init_R,
    int* d_cur_e, int* d_cur_r, int* d_cur_w,
    int* d_best_e, int* d_best_r, int* d_best_w,
    uint64_t* d_rng, uint64_t* d_step,
    int* d_found_flag, uint64_t* d_sol_L, uint64_t* d_sol_R,
    unsigned long long* d_global_best_packed, unsigned long long* d_total_evals)
{
    __shared__ uint64_t s_L[MAXK * BLOCK_256];
    __shared__ uint64_t s_R[MAXK * BLOCK_256];
    __shared__ uint64_t s_tt[MAXK * 4 * BLOCK_256];

    int tid = threadIdx.x;
    int cid = blockIdx.x * BLOCK_256 + tid;
    if (cid >= n_chains) return;

    uint64_t rng[4];
    for (int i = 0; i < 4; ++i) rng[i] = d_rng[(size_t)cid * 4 + i];
    for (int j = 0; j < K; ++j) {
        s_L[j * BLOCK_256 + tid] = d_L[(size_t)cid * MAXK + j];
        s_R[j * BLOCK_256 + tid] = d_R[(size_t)cid * MAXK + j];
    }

    int cur_e = d_cur_e[cid];
    int cur_r = d_cur_r[cid];
    int cur_w = d_cur_w[cid];
    int best_e = d_best_e[cid];
    int best_r = d_best_r[cid];
    int best_w = d_best_w[cid];
    uint64_t step = d_step[cid];

    float frac = (n_chains > 1) ? ((float)cid / (float)(n_chains - 1)) : 0.0f;
    float T_chain = T_min * expf(log_T_ratio * frac);
    float invT = step_inv_temp(T_chain, step, restart_steps);
    unsigned long long local_evals = 0ULL;

    bool already_solved = false;
    if (cur_e < 0) {
        cur_e = eval_256(s_L, s_R, s_tt, tid, K, M, r_weight, cur_r, cur_w);
        ++local_evals;
        if (cur_e < best_e) {
            best_e = cur_e; best_r = cur_r; best_w = cur_w;
            for (int j = 0; j < K; ++j) {
                d_best_L[(size_t)cid * MAXK + j] = s_L[j * BLOCK_256 + tid];
                d_best_R[(size_t)cid * MAXK + j] = s_R[j * BLOCK_256 + tid];
            }
        }
        if (!bench_mode && cur_e == 0) {
            if (atomicCAS(d_found_flag, 0, 1) == 0) {
                for (int j = 0; j < K; ++j) {
                    d_sol_L[j] = s_L[j * BLOCK_256 + tid];
                    d_sol_R[j] = s_R[j * BLOCK_256 + tid];
                }
            }
            already_solved = true;
            step = 1;
        }
    }

    int n_ext = c_n_ext8;
    for (int it = 0; !already_solved && it < steps_per_chunk; ++it) {
        if (!bench_mode && (it & 255) == 0) {
            if (*(volatile int*)d_found_flag != 0) break;
        }
        if (restart_steps > 0 && step > 0 && (step % (uint64_t)restart_steps) == 0) {
            if (warm_mode == 2) {
                for (int j = 0; j < K; ++j) {
                    s_L[j * BLOCK_256 + tid] = d_best_L[(size_t)cid * MAXK + j];
                    s_R[j * BLOCK_256 + tid] = d_best_R[(size_t)cid * MAXK + j];
                }
                cur_e = best_e; cur_r = best_r; cur_w = best_w;
            } else if (warm_mode == 1 && (xoshiro_next64(rng) & 1ULL)) {
                for (int j = 0; j < K; ++j) {
                    s_L[j * BLOCK_256 + tid] = d_init_L[(size_t)cid * MAXK + j];
                    s_R[j * BLOCK_256 + tid] = d_init_R[(size_t)cid * MAXK + j];
                }
                int jp = (int)rng_uniform(rng, (uint32_t)K);
                int bp = (int)c_allowed_bits[jp][rng_uniform(rng, (uint32_t)c_n_allowed[jp])];
                if (xoshiro_next64(rng) & 1ULL) s_L[jp * BLOCK_256 + tid] ^= (1ULL << bp);
                else                           s_R[jp * BLOCK_256 + tid] ^= (1ULL << bp);
                if (s_L[jp * BLOCK_256 + tid] == 0ULL) s_L[jp * BLOCK_256 + tid] = (1ULL << c_allowed_bits[jp][0]);
                if (s_R[jp * BLOCK_256 + tid] == 0ULL || s_R[jp * BLOCK_256 + tid] == s_L[jp * BLOCK_256 + tid])
                    s_R[jp * BLOCK_256 + tid] ^= (1ULL << c_allowed_bits[jp][c_n_allowed[jp] > 1 ? 1 : 0]);
                if (s_R[jp * BLOCK_256 + tid] == 0ULL) s_R[jp * BLOCK_256 + tid] = (1ULL << c_allowed_bits[jp][0]);
                cur_e = eval_256(s_L, s_R, s_tt, tid, K, M, r_weight, cur_r, cur_w);
                ++local_evals;
            } else {
                for (int j = 0; j < K; ++j) {
                    uint64_t nl = rand_mask_dev(rng, j);
                    uint64_t nr = rand_mask_dev(rng, j);
                    if (nl == nr) nr ^= (1ULL << c_allowed_bits[j][0]);
                    if (nr == 0ULL) nr = (1ULL << c_allowed_bits[j][c_n_allowed[j] > 1 ? 1 : 0]);
                    s_L[j * BLOCK_256 + tid] = nl;
                    s_R[j * BLOCK_256 + tid] = nr;
                }
                cur_e = eval_256(s_L, s_R, s_tt, tid, K, M, r_weight, cur_r, cur_w);
                ++local_evals;
            }
            invT = step_inv_temp(T_chain, step, restart_steps);
        } else if ((it & 63) == 0) {
            invT = step_inv_temp(T_chain, step, restart_steps);
        }

        int j1, j2;
        uint64_t oldL1, oldR1, oldL2, oldR2;
        if (propose_move_shared<BLOCK_256>(s_L, s_R, tid, K, n_ext, rng, j1, j2, oldL1, oldR1, oldL2, oldR2)) {
            int nr, nw;
            int ne = eval_256(s_L, s_R, s_tt, tid, K, M, r_weight, nr, nw);
            ++local_evals;
            int de = ne - cur_e;
            if (de <= 0 || rng_u01(rng) < expf(-(float)de * invT)) {
                cur_e = ne; cur_r = nr; cur_w = nw;
                if (ne < best_e) {
                    best_e = ne; best_r = nr; best_w = nw;
                    for (int j = 0; j < K; ++j) {
                        d_best_L[(size_t)cid * MAXK + j] = s_L[j * BLOCK_256 + tid];
                        d_best_R[(size_t)cid * MAXK + j] = s_R[j * BLOCK_256 + tid];
                    }
                }
                if (!bench_mode && ne == 0) {
                    if (atomicCAS(d_found_flag, 0, 1) == 0) {
                        for (int j = 0; j < K; ++j) {
                            d_sol_L[j] = s_L[j * BLOCK_256 + tid];
                            d_sol_R[j] = s_R[j * BLOCK_256 + tid];
                        }
                    }
                    ++step;
                    break;
                }
            } else {
                s_L[j1 * BLOCK_256 + tid] = oldL1;
                s_R[j1 * BLOCK_256 + tid] = oldR1;
                if (j2 >= 0) {
                    s_L[j2 * BLOCK_256 + tid] = oldL2;
                    s_R[j2 * BLOCK_256 + tid] = oldR2;
                }
            }
        }
        ++step;
    }

    for (int i = 0; i < 4; ++i) d_rng[(size_t)cid * 4 + i] = rng[i];
    for (int j = 0; j < K; ++j) {
        d_L[(size_t)cid * MAXK + j] = s_L[j * BLOCK_256 + tid];
        d_R[(size_t)cid * MAXK + j] = s_R[j * BLOCK_256 + tid];
    }
    d_cur_e[cid] = cur_e; d_cur_r[cid] = cur_r; d_cur_w[cid] = cur_w;
    d_best_e[cid] = best_e; d_best_r[cid] = best_r; d_best_w[cid] = best_w;
    d_step[cid] = step;

    atomicMin(d_global_best_packed, (unsigned long long)pack_best(best_e, best_r, best_w));
    atomicAdd(d_total_evals, local_evals);
}

// ============================================================================
// Kernel 3: N = 10 (1024-bit truth tables, 32-lane warp = 1 chain)
// ============================================================================

__device__ __forceinline__ int warp_first_bit(uint32_t v) {
    unsigned nz = __ballot_sync(0xFFFFFFFFu, v != 0u);
    if (!nz) return -1;
    int l = __ffs((int)nz) - 1;
    uint32_t w = __shfl_sync(0xFFFFFFFFu, v, l);
    return (l << 5) + (__ffs((int)w) - 1);
}

__device__ __forceinline__ int warp_test_bit(uint32_t v, int p) {
    uint32_t w = __shfl_sync(0xFFFFFFFFu, v, p >> 5);
    return (int)((w >> (p & 31)) & 1u);
}

__device__ __forceinline__ int warp_popcnt(uint32_t v) {
    int c = __popc(v);
    #pragma unroll
    for (int off = 16; off > 0; off >>= 1) {
        c += __shfl_xor_sync(0xFFFFFFFFu, c, off);
    }
    return c;
}

__device__ __forceinline__ int eval_warp_1024(
    int lane, int warp_in_blk,
    const uint64_t* s_L, const uint64_t* s_R,
    const uint32_t s_X[10][32], const uint32_t s_AX[11][32], const uint32_t s_Y[MAXM][32],
    uint32_t s_tt[WARPS_1024][MAXK][32],
    int K, int M, int r_weight, int& out_rdef, int& out_wt)
{
    uint32_t basis[MAXK];
    int piv[MAXK];
    int nb = 0;

    for (int j = 0; j < K; ++j) {
        uint64_t lm = s_L[warp_in_blk * MAXK + j];
        uint64_t rm = s_R[warp_in_blk * MAXK + j];
        uint32_t lv = 0u, rv = 0u;

        #pragma unroll
        for (int i = 0; i < 10; ++i) {
            uint32_t xi = s_X[i][lane];
            if ((lm >> i) & 1ULL) lv ^= xi;
            if ((rm >> i) & 1ULL) rv ^= xi;
        }
        for (int p = 0; p < j; ++p) {
            uint32_t tp = s_tt[warp_in_blk][p][lane];
            if ((lm >> (10 + p)) & 1ULL) lv ^= tp;
            if ((rm >> (10 + p)) & 1ULL) rv ^= tp;
        }
        uint32_t cur = lv & rv;
        s_tt[warp_in_blk][j][lane] = cur;

        #pragma unroll
        for (int b = 0; b < 11; ++b) {
            if (warp_test_bit(cur, c_AXpiv10[b])) cur ^= s_AX[b][lane];
        }
        #pragma unroll
        for (int b = 0; b < MAXK; ++b) {
            if (b < nb && warp_test_bit(cur, piv[b])) cur ^= basis[b];
        }
        int p = warp_first_bit(cur);
        if (p >= 0) {
            #pragma unroll
            for (int b = 0; b < MAXK; ++b) {
                if (b < nb && warp_test_bit(basis[b], p)) basis[b] ^= cur;
                if (b == nb) {
                    basis[b] = cur;
                    piv[b] = p;
                }
            }
            ++nb;
        }
    }

    int wt = 0;
    int nz = 0;
    for (int q = 0; q < M; ++q) {
        uint32_t r = s_Y[q][lane];
        #pragma unroll
        for (int b = 0; b < MAXK; ++b) {
            if (b < nb && warp_test_bit(r, piv[b])) r ^= basis[b];
        }
        int w = warp_popcnt(r);
        wt += w;
        if (w > 0) {
            s_tt[warp_in_blk][nz][lane] = r;
            ++nz;
        }
    }

    int rdef = 0;
    for (int i = 0; i < nz; ++i) {
        uint32_t ri = s_tt[warp_in_blk][i][lane];
        int p = warp_first_bit(ri);
        if (p < 0) continue;
        ++rdef;
        for (int j = i + 1; j < nz; ++j) {
            uint32_t rj = s_tt[warp_in_blk][j][lane];
            if (warp_test_bit(rj, p)) {
                s_tt[warp_in_blk][j][lane] = rj ^ ri;
            }
        }
    }

    out_rdef = rdef;
    out_wt = wt;
    return rdef * r_weight + wt;
}

__global__ void kernel_1024_warp(
    int n_chains, int K, int M, int r_weight, int steps_per_chunk, int restart_steps,
    int warm_mode, float T_min, float log_T_ratio, bool bench_mode,
    const uint32_t* __restrict__ d_X10,
    const uint32_t* __restrict__ d_AX10,
    const uint32_t* __restrict__ d_Y10_red,
    uint64_t* d_L, uint64_t* d_R, uint64_t* d_best_L, uint64_t* d_best_R,
    const uint64_t* d_init_L, const uint64_t* d_init_R,
    int* d_cur_e, int* d_cur_r, int* d_cur_w,
    int* d_best_e, int* d_best_r, int* d_best_w,
    uint64_t* d_rng, uint64_t* d_step,
    int* d_found_flag, uint64_t* d_sol_L, uint64_t* d_sol_R,
    unsigned long long* d_global_best_packed, unsigned long long* d_total_evals)
{
    __shared__ uint32_t s_X[10][32];
    __shared__ uint32_t s_AX[11][32];
    __shared__ uint32_t s_Y[MAXM][32];
    __shared__ uint64_t s_L[WARPS_1024 * MAXK];
    __shared__ uint64_t s_R[WARPS_1024 * MAXK];
    __shared__ uint32_t s_tt[WARPS_1024][MAXK][32];

    for (int idx = threadIdx.x; idx < 10 * 32; idx += BLOCK_1024)
        s_X[idx >> 5][idx & 31] = d_X10[idx];
    for (int idx = threadIdx.x; idx < 11 * 32; idx += BLOCK_1024)
        s_AX[idx >> 5][idx & 31] = d_AX10[idx];
    for (int idx = threadIdx.x; idx < M * 32; idx += BLOCK_1024)
        s_Y[idx >> 5][idx & 31] = d_Y10_red[idx];
    __syncthreads();

    int lane = threadIdx.x & 31;
    int warp_in_blk = threadIdx.x >> 5;
    int cid = blockIdx.x * WARPS_1024 + warp_in_blk;
    if (cid >= n_chains) return;

    uint64_t rng[4];
    if (lane == 0) {
        for (int i = 0; i < 4; ++i) rng[i] = d_rng[(size_t)cid * 4 + i];
    }
    if (lane < K) {
        s_L[warp_in_blk * MAXK + lane] = d_L[(size_t)cid * MAXK + lane];
        s_R[warp_in_blk * MAXK + lane] = d_R[(size_t)cid * MAXK + lane];
    }
    __syncwarp(0xFFFFFFFFu);

    int cur_e = d_cur_e[cid];
    int cur_r = d_cur_r[cid];
    int cur_w = d_cur_w[cid];
    int best_e = d_best_e[cid];
    int best_r = d_best_r[cid];
    int best_w = d_best_w[cid];
    uint64_t step = d_step[cid];

    float frac = (n_chains > 1) ? ((float)cid / (float)(n_chains - 1)) : 0.0f;
    float T_chain = T_min * expf(log_T_ratio * frac);
    float invT = step_inv_temp(T_chain, step, restart_steps);
    unsigned long long local_evals = 0ULL;

    bool already_solved = false;
    if (cur_e < 0) {
        cur_e = eval_warp_1024(lane, warp_in_blk, s_L, s_R, s_X, s_AX, s_Y, s_tt,
                               K, M, r_weight, cur_r, cur_w);
        if (lane == 0) ++local_evals;
        if (cur_e < best_e) {
            best_e = cur_e; best_r = cur_r; best_w = cur_w;
            if (lane < K) {
                d_best_L[(size_t)cid * MAXK + lane] = s_L[warp_in_blk * MAXK + lane];
                d_best_R[(size_t)cid * MAXK + lane] = s_R[warp_in_blk * MAXK + lane];
            }
        }
        if (!bench_mode && cur_e == 0) {
            int won = 0;
            if (lane == 0) won = (atomicCAS(d_found_flag, 0, 1) == 0);
            won = __shfl_sync(0xFFFFFFFFu, won, 0);
            if (won && lane < K) {
                d_sol_L[lane] = s_L[warp_in_blk * MAXK + lane];
                d_sol_R[lane] = s_R[warp_in_blk * MAXK + lane];
            }
            already_solved = true;
            step = 1;
        }
    }

    for (int it = 0; !already_solved && it < steps_per_chunk; ++it) {
        if (!bench_mode && (it & 255) == 0) {
            int f = 0;
            if (lane == 0) f = *(volatile int*)d_found_flag;
            f = __shfl_sync(0xFFFFFFFFu, f, 0);
            if (f != 0) break;
        }

        if (restart_steps > 0 && step > 0 && (step % (uint64_t)restart_steps) == 0) {
            int action = 0; // 0 = cold random, 1 = warm reinit, 2 = revert to best
            if (lane == 0) {
                if (warm_mode == 2) action = 2;
                else if (warm_mode == 1 && (xoshiro_next64(rng) & 1ULL)) action = 1;
                else action = 0;
            }
            action = __shfl_sync(0xFFFFFFFFu, action, 0);

            if (action == 2) {
                if (lane < K) {
                    s_L[warp_in_blk * MAXK + lane] = d_best_L[(size_t)cid * MAXK + lane];
                    s_R[warp_in_blk * MAXK + lane] = d_best_R[(size_t)cid * MAXK + lane];
                }
                __syncwarp(0xFFFFFFFFu);
                cur_e = best_e; cur_r = best_r; cur_w = best_w;
            } else {
                if (lane == 0) {
                    if (action == 1) {
                        for (int j = 0; j < K; ++j) {
                            s_L[warp_in_blk * MAXK + j] = d_init_L[(size_t)cid * MAXK + j];
                            s_R[warp_in_blk * MAXK + j] = d_init_R[(size_t)cid * MAXK + j];
                        }
                        int jp = (int)rng_uniform(rng, (uint32_t)K);
                        int bp = (int)c_allowed_bits[jp][rng_uniform(rng, (uint32_t)c_n_allowed[jp])];
                        if (xoshiro_next64(rng) & 1ULL) s_L[warp_in_blk * MAXK + jp] ^= (1ULL << bp);
                        else                           s_R[warp_in_blk * MAXK + jp] ^= (1ULL << bp);
                        if (s_L[warp_in_blk * MAXK + jp] == 0ULL)
                            s_L[warp_in_blk * MAXK + jp] = (1ULL << c_allowed_bits[jp][0]);
                        if (s_R[warp_in_blk * MAXK + jp] == 0ULL ||
                            s_R[warp_in_blk * MAXK + jp] == s_L[warp_in_blk * MAXK + jp])
                            s_R[warp_in_blk * MAXK + jp] ^=
                                (1ULL << c_allowed_bits[jp][c_n_allowed[jp] > 1 ? 1 : 0]);
                        if (s_R[warp_in_blk * MAXK + jp] == 0ULL)
                            s_R[warp_in_blk * MAXK + jp] = (1ULL << c_allowed_bits[jp][0]);
                    } else {
                        for (int j = 0; j < K; ++j) {
                            uint64_t nl = rand_mask_dev(rng, j);
                            uint64_t nr = rand_mask_dev(rng, j);
                            if (nl == nr) nr ^= (1ULL << c_allowed_bits[j][0]);
                            if (nr == 0ULL) nr = (1ULL << c_allowed_bits[j][c_n_allowed[j] > 1 ? 1 : 0]);
                            s_L[warp_in_blk * MAXK + j] = nl;
                            s_R[warp_in_blk * MAXK + j] = nr;
                        }
                    }
                }
                __syncwarp(0xFFFFFFFFu);
                cur_e = eval_warp_1024(lane, warp_in_blk, s_L, s_R, s_X, s_AX, s_Y, s_tt,
                                       K, M, r_weight, cur_r, cur_w);
                if (lane == 0) ++local_evals;
            }
            invT = step_inv_temp(T_chain, step, restart_steps);
        } else if ((it & 63) == 0) {
            invT = step_inv_temp(T_chain, step, restart_steps);
        }

        int j1 = 0, j2 = -1;
        uint64_t oldL1 = 0ULL, oldR1 = 0ULL, oldL2 = 0ULL, oldR2 = 0ULL;
        int valid = 0;
        if (lane == 0) {
            valid = propose_move_shared<1>(s_L + warp_in_blk * MAXK, s_R + warp_in_blk * MAXK,
                                           0, K, 10, rng, j1, j2, oldL1, oldR1, oldL2, oldR2) ? 1 : 0;
        }
        __syncwarp(0xFFFFFFFFu);
        valid = __shfl_sync(0xFFFFFFFFu, valid, 0);

        if (valid) {
            int nr, nw;
            int ne = eval_warp_1024(lane, warp_in_blk, s_L, s_R, s_X, s_AX, s_Y, s_tt,
                                    K, M, r_weight, nr, nw);
            int accept = 0;
            if (lane == 0) {
                ++local_evals;
                int de = ne - cur_e;
                accept = (de <= 0 || rng_u01(rng) < expf(-(float)de * invT)) ? 1 : 0;
            }
            accept = __shfl_sync(0xFFFFFFFFu, accept, 0);

            if (accept) {
                cur_e = ne; cur_r = nr; cur_w = nw;
                if (ne < best_e) {
                    best_e = ne; best_r = nr; best_w = nw;
                    if (lane < K) {
                        d_best_L[(size_t)cid * MAXK + lane] = s_L[warp_in_blk * MAXK + lane];
                        d_best_R[(size_t)cid * MAXK + lane] = s_R[warp_in_blk * MAXK + lane];
                    }
                }
                if (!bench_mode && ne == 0) {
                    int won = 0;
                    if (lane == 0) won = (atomicCAS(d_found_flag, 0, 1) == 0);
                    won = __shfl_sync(0xFFFFFFFFu, won, 0);
                    if (won && lane < K) {
                        d_sol_L[lane] = s_L[warp_in_blk * MAXK + lane];
                        d_sol_R[lane] = s_R[warp_in_blk * MAXK + lane];
                    }
                    ++step;
                    break;
                }
            } else {
                if (lane == 0) {
                    s_L[warp_in_blk * MAXK + j1] = oldL1;
                    s_R[warp_in_blk * MAXK + j1] = oldR1;
                    if (j2 >= 0) {
                        s_L[warp_in_blk * MAXK + j2] = oldL2;
                        s_R[warp_in_blk * MAXK + j2] = oldR2;
                    }
                }
                __syncwarp(0xFFFFFFFFu);
            }
        }
        ++step;
    }

    if (lane == 0) {
        for (int i = 0; i < 4; ++i) d_rng[(size_t)cid * 4 + i] = rng[i];
        d_cur_e[cid] = cur_e; d_cur_r[cid] = cur_r; d_cur_w[cid] = cur_w;
        d_best_e[cid] = best_e; d_best_r[cid] = best_r; d_best_w[cid] = best_w;
        d_step[cid] = step;
        atomicMin(d_global_best_packed, (unsigned long long)pack_best(best_e, best_r, best_w));
        atomicAdd(d_total_evals, local_evals);
    }
    if (lane < K) {
        d_L[(size_t)cid * MAXK + lane] = s_L[warp_in_blk * MAXK + lane];
        d_R[(size_t)cid * MAXK + lane] = s_R[warp_in_blk * MAXK + lane];
    }
}

// ============================================================================
// Self-Test Verification Kernels (1 circuit per kernel call)
// ============================================================================

__global__ void selftest_eval64_kernel(
    const uint64_t* L, const uint64_t* R, int K, int M, int r_weight,
    int* out_e, int* out_r, int* out_w)
{
    __shared__ uint64_t s_L[MAXK * BLOCK_64];
    __shared__ uint64_t s_R[MAXK * BLOCK_64];
    __shared__ uint64_t s_tt[MAXK * BLOCK_64];
    if (threadIdx.x == 0) {
        for (int j = 0; j < K; ++j) {
            s_L[j * BLOCK_64] = L[j];
            s_R[j * BLOCK_64] = R[j];
        }
        int r = 0, w = 0;
        int e = eval_64(s_L, s_R, s_tt, 0, K, M, r_weight, r, w);
        *out_e = e; *out_r = r; *out_w = w;
    }
}

__global__ void selftest_eval256_kernel(
    const uint64_t* L, const uint64_t* R, int K, int M, int r_weight,
    int* out_e, int* out_r, int* out_w)
{
    __shared__ uint64_t s_L[MAXK * BLOCK_256];
    __shared__ uint64_t s_R[MAXK * BLOCK_256];
    __shared__ uint64_t s_tt[MAXK * 4 * BLOCK_256];
    if (threadIdx.x == 0) {
        for (int j = 0; j < K; ++j) {
            s_L[j * BLOCK_256] = L[j];
            s_R[j * BLOCK_256] = R[j];
        }
        int r = 0, w = 0;
        int e = eval_256(s_L, s_R, s_tt, 0, K, M, r_weight, r, w);
        *out_e = e; *out_r = r; *out_w = w;
    }
}

__global__ void selftest_eval1024_kernel(
    const uint32_t* d_X10, const uint32_t* d_AX10, const uint32_t* d_Y10_red,
    const uint64_t* L, const uint64_t* R, int K, int M, int r_weight,
    int* out_e, int* out_r, int* out_w)
{
    __shared__ uint32_t s_X[10][32];
    __shared__ uint32_t s_AX[11][32];
    __shared__ uint32_t s_Y[MAXM][32];
    __shared__ uint64_t s_L[WARPS_1024 * MAXK];
    __shared__ uint64_t s_R[WARPS_1024 * MAXK];
    __shared__ uint32_t s_tt[WARPS_1024][MAXK][32];

    for (int idx = threadIdx.x; idx < 10 * 32; idx += 32)
        s_X[idx >> 5][idx & 31] = d_X10[idx];
    for (int idx = threadIdx.x; idx < 11 * 32; idx += 32)
        s_AX[idx >> 5][idx & 31] = d_AX10[idx];
    for (int idx = threadIdx.x; idx < M * 32; idx += 32)
        s_Y[idx >> 5][idx & 31] = d_Y10_red[idx];
    if (threadIdx.x < K) {
        s_L[threadIdx.x] = L[threadIdx.x];
        s_R[threadIdx.x] = R[threadIdx.x];
    }
    __syncwarp(0xFFFFFFFFu);

    int r = 0, w = 0;
    int e = eval_warp_1024((int)threadIdx.x, 0, s_L, s_R, s_X, s_AX, s_Y, s_tt,
                           K, M, r_weight, r, w);
    if (threadIdx.x == 0) {
        *out_e = e; *out_r = r; *out_w = w;
    }
}

// ============================================================================
// Host Data Structures, Problems, Reference Evaluator, JSON & Verifier
// ============================================================================

struct HostBits {
    int n_words;
    uint64_t w[16]; // max 1024 bits = 16 * 64

    void init(int N) {
        n_words = (1 << N) / 64;
        memset(w, 0, sizeof(w));
    }
    void zero() { memset(w, 0, sizeof(uint64_t) * n_words); }
    bool is_zero() const {
        uint64_t a = 0;
        for (int i = 0; i < n_words; ++i) a |= w[i];
        return a == 0;
    }
    void xor_with(const HostBits& o) {
        for (int i = 0; i < n_words; ++i) w[i] ^= o.w[i];
    }
    void set_and(const HostBits& a, const HostBits& b) {
        for (int i = 0; i < n_words; ++i) w[i] = a.w[i] & b.w[i];
    }
    int popcnt() const {
        int s = 0;
        for (int i = 0; i < n_words; ++i) s += __builtin_popcountll(w[i]);
        return s;
    }
    bool test(int bit) const { return ((w[bit >> 6] >> (bit & 63)) & 1ULL) != 0ULL; }
    void set(int bit) { w[bit >> 6] |= (1ULL << (bit & 63)); }
    int first_bit() const {
        for (int i = 0; i < n_words; ++i) {
            if (w[i]) return (i << 6) + __builtin_ctzll(w[i]);
        }
        return -1;
    }
};

struct GatePair {
    uint64_t L;
    uint64_t R;
};

struct HostProblem {
    std::string name;
    int N = 0;
    int M = 0;
    int P_fixed = 0;
    int n_ext = 0;
    int ax_nb = 0;
    HostBits X[MAXN];
    HostBits X_ext[MAX_FIXED_EXT];
    HostBits Y_tt[MAXM];
    HostBits Y_tt_red[MAXM];
    HostBits AX_ext_basis[1 + MAX_FIXED_EXT];
    int AX_ext_piv[1 + MAX_FIXED_EXT];
    std::vector<GatePair> prefix_gates;
    std::vector<int> lut;

    void init_common() {
        P_fixed = 0;
        n_ext = N;
        ax_nb = 0;
        prefix_gates.clear();
        for (int i = 0; i < N; ++i) {
            X[i].init(N);
            for (int v = 0; v < (1 << N); ++v) {
                if ((v >> i) & 1) X[i].set(v);
            }
            X_ext[i] = X[i];
        }
        for (int q = 0; q < M; ++q) Y_tt[q].init(N);
    }

    void rebuild_ax_and_targets() {
        HostBits one;
        one.init(N);
        for (int v = 0; v < (1 << N); ++v) one.set(v);

        int nw = 0;
        auto add_ax = [&](HostBits cur) {
            for (int b = 0; b < nw; ++b) {
                if (cur.test(AX_ext_piv[b])) cur.xor_with(AX_ext_basis[b]);
            }
            int p = cur.first_bit();
            if (p < 0) return;
            for (int b = 0; b < nw; ++b) {
                if (AX_ext_basis[b].test(p)) AX_ext_basis[b].xor_with(cur);
            }
            AX_ext_basis[nw] = cur;
            AX_ext_piv[nw] = p;
            nw++;
        };
        add_ax(one);
        for (int i = 0; i < n_ext; ++i) add_ax(X_ext[i]);
        ax_nb = nw;

        for (int q = 0; q < M; ++q) {
            HostBits r = Y_tt[q];
            for (int b = 0; b < ax_nb; ++b) {
                if (r.test(AX_ext_piv[b])) r.xor_with(AX_ext_basis[b]);
            }
            Y_tt_red[q] = r;
        }
    }

    void finalize_targets() {
        n_ext = N + P_fixed;
        rebuild_ax_and_targets();
    }

    void apply_fixed_prefix(const std::vector<GatePair>& warm, int fixed_p) {
        if (fixed_p < 0 || fixed_p > MAX_FIXED) {
            fprintf(stderr, "Error: --fixed-prefix=%d out of range [0..%d]\n", fixed_p, MAX_FIXED);
            exit(1);
        }
        if (fixed_p == 0) {
            P_fixed = 0;
            n_ext = N;
            prefix_gates.clear();
            for (int i = 0; i < N; ++i) X_ext[i] = X[i];
            rebuild_ax_and_targets();
            return;
        }
        if ((int)warm.size() < fixed_p) {
            fprintf(stderr, "Error: --fixed-prefix=%d requires at least %d gates in warmstart (got %zu)\n",
                    fixed_p, fixed_p, warm.size());
            exit(1);
        }
        P_fixed = fixed_p;
        prefix_gates.assign(warm.begin(), warm.begin() + fixed_p);
        for (int i = 0; i < N; ++i) X_ext[i] = X[i];
        for (int j = 0; j < fixed_p; ++j) {
            uint64_t lm = warm[j].L, rm = warm[j].R;
            uint64_t max_mask = (1ULL << (N + j)) - 1ULL;
            if (lm == 0ULL || rm == 0ULL || lm == rm || lm > max_mask || rm > max_mask) {
                fprintf(stderr, "Error: Illegal fixed prefix gate %d (L=%llu R=%llu max=%llu)\n",
                        j, (unsigned long long)lm, (unsigned long long)rm, (unsigned long long)max_mask);
                exit(1);
            }
            HostBits lv, rv;
            lv.init(N); rv.init(N);
            for (int idx = 0; idx < N + j; ++idx) {
                if ((lm >> idx) & 1ULL) lv.xor_with(X_ext[idx]);
                if ((rm >> idx) & 1ULL) rv.xor_with(X_ext[idx]);
            }
            X_ext[N + j].init(N);
            X_ext[N + j].set_and(lv, rv);
        }
        n_ext = N + fixed_p;
        rebuild_ax_and_targets();
    }
};

static bool parse_int_array_after_key(const std::string& content, const char* key,
                                      std::vector<int>& out_vals)
{
    out_vals.clear();
    size_t search_from = 0;
    if (key != nullptr) {
        std::string pat = std::string("\"") + key + "\"";
        size_t kpos = content.find(pat);
        if (kpos == std::string::npos) return false;
        size_t colon = content.find(':', kpos + pat.size());
        if (colon == std::string::npos) return false;
        search_from = colon + 1;
    }
    size_t pos = content.find('[', search_from);
    size_t end = content.find(']', pos == std::string::npos ? 0 : pos);
    if (pos == std::string::npos || end == std::string::npos) return false;

    std::string sub = content.substr(pos + 1, end - pos - 1);
    const char* p = sub.c_str();
    while (*p) {
        while (*p && (*p == ' ' || *p == '\t' || *p == '\n' || *p == '\r' || *p == ',')) ++p;
        if (!*p) break;
        char* ep = nullptr;
        long v = strtol(p, &ep, 0);
        if (ep == p) return false;
        out_vals.push_back((int)v);
        p = ep;
    }
    return true;
}

static std::vector<int> parse_int_list_file(const std::string& path) {
    std::ifstream f(path);
    if (!f) {
        fprintf(stderr, "Error: cannot open LUT file '%s'\n", path.c_str());
        exit(1);
    }
    std::string content((std::istreambuf_iterator<char>(f)), std::istreambuf_iterator<char>());
    std::vector<int> vals;
    if (parse_int_array_after_key(content, "lut", vals) ||
        parse_int_array_after_key(content, nullptr, vals)) {
        return vals;
    }
    fprintf(stderr, "Error: LUT JSON file '%s' must contain a JSON integer array [...] or \"lut\": [...]\n",
            path.c_str());
    exit(1);
}

static std::vector<int> load_lut_from_warm_json(const std::string& path) {
    std::vector<int> vals;
    if (path.empty()) return vals;
    std::ifstream f(path);
    if (!f) return vals;
    std::string content((std::istreambuf_iterator<char>(f)), std::istreambuf_iterator<char>());
    if (parse_int_array_after_key(content, "lut", vals) && !vals.empty()) {
        printf("[WARM] loaded %zu-entry LUT from %s\n", vals.size(), path.c_str());
        fflush(stdout);
        return vals;
    }
    vals.clear();
    return vals;
}

static std::vector<int> parse_lut_hex(const std::string& csv) {
    std::vector<int> vals;
    std::stringstream ss(csv);
    std::string tok;
    while (std::getline(ss, tok, ',')) {
        size_t a = tok.find_first_not_of(" \t\r\n");
        if (a == std::string::npos) continue;
        size_t b = tok.find_last_not_of(" \t\r\n");
        std::string s = tok.substr(a, b - a + 1);
        char* ep = nullptr;
        unsigned long v = strtoul(s.c_str(), &ep, 16);
        if (ep == s.c_str() || *ep != '\0') {
            fprintf(stderr, "Error: invalid hex entry '%s' in --lut-hex\n", s.c_str());
            exit(1);
        }
        vals.push_back((int)v);
    }
    return vals;
}

static HostProblem build_problem(const std::string& prob_name, const std::vector<int>& custom_lut, int custom_m) {
    HostProblem P;
    P.name = prob_name;

    if (prob_name == "Dillon6") {
        static const uint8_t lut[64] = {
            0, 54, 48, 13, 15, 18, 53, 35, 25, 63, 45, 52, 3, 20, 41, 33,
            59, 36, 2, 34, 10, 8, 57, 37, 60, 19, 42, 14, 50, 26, 58, 24,
            39, 27, 21, 17, 16, 29, 1, 62, 47, 40, 51, 56, 7, 43, 44, 38,
            31, 11, 4, 28, 61, 46, 5, 49, 9, 6, 23, 32, 30, 12, 55, 22
        };
        P.N = 6; P.M = 6; P.init_common();
        for (int v = 0; v < 64; ++v)
            for (int q = 0; q < 6; ++q)
                if ((lut[v] >> q) & 1) P.Y_tt[q].set(v);
    } else if (prob_name == "M3") {
        P.N = 6; P.M = 3; P.init_common();
        for (int v = 0; v < 64; ++v) {
            int p = ((v & 7) * ((v >> 3) & 7)) & 7;
            for (int q = 0; q < 3; ++q) if ((p >> q) & 1) P.Y_tt[q].set(v);
        }
    } else if (prob_name == "P3") {
        P.N = 6; P.M = 3; P.init_common();
        for (int v = 0; v < 64; ++v) {
            int a = v & 7, b = (v >> 3) & 7, c = 0;
            for (int i = 0; i < 3; ++i) if ((a >> i) & 1) c ^= (b << i);
            for (int q = 0; q < 3; ++q) if ((c >> q) & 1) P.Y_tt[q].set(v);
        }
    } else if (prob_name == "FullMul3") {
        P.N = 6; P.M = 6; P.init_common();
        for (int v = 0; v < 64; ++v) {
            int p = (v & 7) * ((v >> 3) & 7);
            for (int q = 0; q < 6; ++q) if ((p >> q) & 1) P.Y_tt[q].set(v);
        }
    } else if (prob_name == "Custom6") {
        if ((int)custom_lut.size() != 64) {
            fprintf(stderr, "Error: Custom6 requires 64-entry LUT (--lut-hex or --lut-file), got %zu\n",
                    custom_lut.size());
            exit(1);
        }
        P.N = 6;
        P.M = (custom_m > 0) ? custom_m : 6;
        if (P.M < 1 || P.M > MAXM) {
            fprintf(stderr, "Error: M=%d out of range [1..%d]\n", P.M, MAXM);
            exit(1);
        }
        P.lut = custom_lut;
        P.init_common();
        for (int v = 0; v < 64; ++v) {
            if (custom_lut[v] < 0 || custom_lut[v] >= 64) {
                fprintf(stderr, "Error: Custom6 LUT entry %d = %d out of [0..63]\n", v, custom_lut[v]);
                exit(1);
            }
            for (int q = 0; q < P.M; ++q)
                if ((custom_lut[v] >> q) & 1) P.Y_tt[q].set(v);
        }
    } else if (prob_name == "M4") {
        P.N = 8; P.M = 4; P.init_common();
        for (int v = 0; v < 256; ++v) {
            int p = ((v & 15) * ((v >> 4) & 15)) & 15;
            for (int q = 0; q < 4; ++q) if ((p >> q) & 1) P.Y_tt[q].set(v);
        }
    } else if (prob_name == "Mul4") {
        P.N = 8; P.M = 7; P.init_common();
        for (int v = 0; v < 256; ++v) {
            int a = v & 15, b = (v >> 4) & 15, c = 0;
            for (int i = 0; i < 4; ++i) if ((a >> i) & 1) c ^= (b << i);
            for (int q = 0; q < 7; ++q) if ((c >> q) & 1) P.Y_tt[q].set(v);
        }
    } else if (prob_name == "FullMul4") {
        P.N = 8; P.M = 8; P.init_common();
        for (int v = 0; v < 256; ++v) {
            int p = (v & 15) * ((v >> 4) & 15);
            for (int q = 0; q < 8; ++q) if ((p >> q) & 1) P.Y_tt[q].set(v);
        }
    } else if (prob_name == "P4") {
        P.N = 8; P.M = 4; P.init_common();
        for (int v = 0; v < 256; ++v) {
            int a = v & 15, b = (v >> 4) & 15, c = 0;
            for (int i = 0; i < 4; ++i) if ((a >> i) & 1) c ^= (b << i);
            for (int q = 0; q < 4; ++q) if ((c >> q) & 1) P.Y_tt[q].set(v);
        }
    } else if (prob_name == "Custom8") {
        if ((int)custom_lut.size() != 256) {
            fprintf(stderr, "Error: Custom8 requires 256-entry LUT (--lut-hex or --lut-file), got %zu\n",
                    custom_lut.size());
            exit(1);
        }
        P.N = 8;
        P.M = (custom_m > 0) ? custom_m : 8;
        if (P.M < 1 || P.M > MAXM) {
            fprintf(stderr, "Error: M=%d out of range [1..%d]\n", P.M, MAXM);
            exit(1);
        }
        P.lut = custom_lut;
        P.init_common();
        for (int v = 0; v < 256; ++v) {
            if (custom_lut[v] < 0 || custom_lut[v] >= 256) {
                fprintf(stderr, "Error: Custom8 LUT entry %d = %d out of [0..255]\n", v, custom_lut[v]);
                exit(1);
            }
            for (int q = 0; q < P.M; ++q)
                if ((custom_lut[v] >> q) & 1) P.Y_tt[q].set(v);
        }
    } else if (prob_name == "Mul5") {
        P.N = 10; P.M = 9; P.init_common();
        for (int v = 0; v < 1024; ++v) {
            int a = v & 31, b = (v >> 5) & 31, c = 0;
            for (int i = 0; i < 5; ++i) if ((a >> i) & 1) c ^= (b << i);
            for (int q = 0; q < 9; ++q) if ((c >> q) & 1) P.Y_tt[q].set(v);
        }
    } else if (prob_name == "M5") {
        P.N = 10; P.M = 5; P.init_common();
        for (int v = 0; v < 1024; ++v) {
            int p = ((v & 31) * ((v >> 5) & 31)) & 31;
            for (int q = 0; q < 5; ++q) if ((p >> q) & 1) P.Y_tt[q].set(v);
        }
    } else {
        fprintf(stderr, "Error: unknown problem '%s'\n", prob_name.c_str());
        exit(1);
    }

    P.finalize_targets();
    return P;
}

static int evaluate_host(const HostProblem& P, const uint64_t* L, const uint64_t* R,
                         int K, int r_weight, int* out_rdef = nullptr, int* out_wt = nullptr)
{
    HostBits tt[MAXK];
    HostBits basis[MAXK];
    int piv[MAXK];
    HostBits res_elim[MAXM];
    int nb = 0;

    for (int j = 0; j < K; ++j) {
        HostBits lv, rv;
        lv.init(P.N); rv.init(P.N);
        uint64_t lm = L[j], rm = R[j];
        for (int i = 0; i < P.n_ext; ++i) {
            if ((lm >> i) & 1ULL) lv.xor_with(P.X_ext[i]);
            if ((rm >> i) & 1ULL) rv.xor_with(P.X_ext[i]);
        }
        for (int p = 0; p < j; ++p) {
            if ((lm >> (P.n_ext + p)) & 1ULL) lv.xor_with(tt[p]);
            if ((rm >> (P.n_ext + p)) & 1ULL) rv.xor_with(tt[p]);
        }
        tt[j].init(P.N);
        tt[j].set_and(lv, rv);

        HostBits cur = tt[j];
        for (int b = 0; b < P.ax_nb; ++b)
            if (cur.test(P.AX_ext_piv[b])) cur.xor_with(P.AX_ext_basis[b]);
        for (int b = 0; b < nb; ++b)
            if (cur.test(piv[b])) cur.xor_with(basis[b]);
        int p = cur.first_bit();
        if (p >= 0) {
            for (int b = 0; b < nb; ++b)
                if (basis[b].test(p)) basis[b].xor_with(cur);
            basis[nb] = cur;
            piv[nb] = p;
            ++nb;
        }
    }

    int wt = 0, nz = 0;
    for (int q = 0; q < P.M; ++q) {
        HostBits r = P.Y_tt_red[q];
        for (int b = 0; b < nb; ++b)
            if (r.test(piv[b])) r.xor_with(basis[b]);
        int w = r.popcnt();
        wt += w;
        if (w > 0) res_elim[nz++] = r;
    }

    int rdef = 0;
    for (int i = 0; i < nz; ++i) {
        int p = res_elim[i].first_bit();
        if (p < 0) continue;
        ++rdef;
        for (int j = i + 1; j < nz; ++j)
            if (res_elim[j].test(p)) res_elim[j].xor_with(res_elim[i]);
    }
    if (out_rdef) *out_rdef = rdef;
    if (out_wt)   *out_wt = wt;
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

static bool extract_verify_and_dump(
    const HostProblem& P, const uint64_t* L, const uint64_t* R, int K,
    const std::string& out_json, int& out_and_depth,
    std::vector<uint64_t>* out_masks_ptr = nullptr)
{
    int N = P.N, M = P.M;
    int NW = 1 + N + K;

    std::vector<HostBits> wires(NW);
    wires[0].init(N);
    for (int v = 0; v < (1 << N); ++v) wires[0].set(v);
    for (int i = 0; i < N; ++i) wires[1 + i] = P.X[i];

    for (int j = 0; j < K; ++j) {
        HostBits lv, rv;
        lv.init(N); rv.init(N);
        for (int i = 0; i < N; ++i) {
            if ((L[j] >> i) & 1ULL) lv.xor_with(P.X[i]);
            if ((R[j] >> i) & 1ULL) rv.xor_with(P.X[i]);
        }
        for (int p = 0; p < j; ++p) {
            if ((L[j] >> (N + p)) & 1ULL) lv.xor_with(wires[1 + N + p]);
            if ((R[j] >> (N + p)) & 1ULL) rv.xor_with(wires[1 + N + p]);
        }
        wires[1 + N + j].init(N);
        wires[1 + N + j].set_and(lv, rv);
    }

    std::vector<HostBits> B(NW);
    std::vector<uint64_t> C(NW, 0ULL);
    std::vector<int> piv(NW, -1);
    int nb = 0;
    for (int w = 0; w < NW; ++w) {
        HostBits cur = wires[w];
        uint64_t coef = (1ULL << w);
        for (int b = 0; b < nb; ++b) {
            if (cur.test(piv[b])) {
                cur.xor_with(B[b]);
                coef ^= C[b];
            }
        }
        int p = cur.first_bit();
        if (p >= 0) {
            B[nb] = cur;
            C[nb] = coef;
            piv[nb] = p;
            ++nb;
        }
    }

    std::vector<uint64_t> out_masks(M, 0ULL);
    for (int q = 0; q < M; ++q) {
        HostBits cur = P.Y_tt[q];
        uint64_t coef = 0ULL;
        for (int b = 0; b < nb; ++b) {
            if (cur.test(piv[b])) {
                cur.xor_with(B[b]);
                coef ^= C[b];
            }
        }
        if (!cur.is_zero()) {
            fprintf(stderr, "ERROR: GF(2) extraction failed at output %d\n", q);
            return false;
        }
        out_masks[q] = coef;
    }

    // Exhaustive 2^N simulation check (matching verify_mc_circuit.py bit-for-bit)
    for (int j = 0; j < K; ++j) {
        uint64_t max_mask = (1ULL << (N + j)) - 1ULL;
        if (L[j] == 0ULL || R[j] == 0ULL || L[j] == R[j] ||
            L[j] > max_mask || R[j] > max_mask) {
            fprintf(stderr, "ERROR: Illegal gate %d masks L=%llu R=%llu\n",
                    j, (unsigned long long)L[j], (unsigned long long)R[j]);
            return false;
        }
    }

    int mismatches = 0;
    std::vector<uint8_t> sim_wires(NW, 0);
    for (int v = 0; v < (1 << N); ++v) {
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
            uint8_t exp_bit = P.Y_tt[q].test(v) ? 1 : 0;
            if (got != exp_bit) ++mismatches;
        }
    }
    if (mismatches != 0) {
        fprintf(stderr, "ERROR: Exhaustive 2^%d verification found %d mismatches!\n", N, mismatches);
        return false;
    }

    out_and_depth = compute_and_depth(N, K, L, R);
    if (out_masks_ptr) *out_masks_ptr = out_masks;

    if (!out_json.empty()) {
        std::ofstream f(out_json);
        if (!f) {
            fprintf(stderr, "ERROR: Cannot write output JSON '%s'\n", out_json.c_str());
            return false;
        }
        f << "{\n"
          << "  \"problem\": \"" << P.name << "\",\n"
          << "  \"n_inputs\": " << N << ",\n"
          << "  \"n_outputs\": " << M << ",\n"
          << "  \"and_count\": " << K << ",\n"
          << "  \"and_depth\": " << out_and_depth << ",\n"
          << "  \"gates\": [\n";
        for (int j = 0; j < K; ++j) {
            f << "    {\"L\": " << L[j] << ", \"R\": " << R[j] << "}"
              << (j + 1 < K ? "," : "") << "\n";
        }
        f << "  ],\n"
          << "  \"output_masks\": [";
        for (int q = 0; q < M; ++q) {
            f << out_masks[q] << (q + 1 < M ? ", " : "");
        }
        f << "]";
        if (!P.lut.empty()) {
            f << ",\n  \"lut\": [";
            for (size_t i = 0; i < P.lut.size(); ++i) {
                f << P.lut[i] << (i + 1 < P.lut.size() ? ", " : "");
            }
            f << "]";
        }
        f << "\n}\n";
    }
    return true;
}

// ============================================================================
// Minimal JSON Parser for Warm-Start Circuits
// ============================================================================

static bool parse_uint_after_key(const std::string& s, size_t start, size_t end,
                                 const char* key, uint64_t& val)
{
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

static std::vector<GatePair> load_warm_json(const std::string& path) {
    std::vector<GatePair> gates;
    if (path.empty()) return gates;
    std::ifstream f(path);
    if (!f) {
        fprintf(stderr, "Error: cannot open warm-start JSON '%s'\n", path.c_str());
        exit(1);
    }
    std::string s((std::istreambuf_iterator<char>(f)), std::istreambuf_iterator<char>());
    size_t gpos = s.find("\"gates\"");
    if (gpos == std::string::npos) {
        fprintf(stderr, "Error: warm-start JSON '%s' has no \"gates\" field\n", path.c_str());
        exit(1);
    }
    size_t arr_start = s.find('[', gpos);
    size_t arr_end   = s.find(']', arr_start);
    if (arr_start == std::string::npos || arr_end == std::string::npos) {
        fprintf(stderr, "Error: malformed \"gates\" array in '%s'\n", path.c_str());
        exit(1);
    }
    size_t cur = arr_start + 1;
    while (cur < arr_end) {
        size_t ob = s.find('{', cur);
        if (ob == std::string::npos || ob >= arr_end) break;
        size_t cb = s.find('}', ob);
        if (cb == std::string::npos || cb > arr_end) break;
        uint64_t lv = 0, rv = 0;
        if (parse_uint_after_key(s, ob, cb, "L", lv) &&
            parse_uint_after_key(s, ob, cb, "R", rv)) {
            gates.push_back({lv, rv});
        }
        cur = cb + 1;
    }
    printf("[WARM] loaded %zu gates from %s\n", gates.size(), path.c_str());
    fflush(stdout);
    return gates;
}

// ============================================================================
// Host RNG & Layer / Allowed-Mask Setup
// ============================================================================

struct HostXoshiro {
    uint64_t s[4];
    explicit HostXoshiro(uint64_t seed = 1) {
        for (int i = 0; i < 4; ++i) {
            seed += 0x9e3779b97f4a7c15ULL;
            uint64_t z = seed;
            z = (z ^ (z >> 30)) * 0xbf58476d1ce4e5b9ULL;
            z = (z ^ (z >> 27)) * 0x94d049bb133111ebULL;
            s[i] = z ^ (z >> 31);
        }
    }
    uint64_t next() {
        uint64_t r = s[0] + s[3];
        r = ((r << 23) | (r >> 41)) + s[0];
        uint64_t t = s[1] << 17;
        s[2] ^= s[0]; s[3] ^= s[1]; s[1] ^= s[2]; s[0] ^= s[3];
        s[2] ^= t; s[3] = (s[3] << 45) | (s[3] >> 19);
        return r;
    }
    uint32_t uniform(uint32_t n) { return (uint32_t)(next() % n); }
};

struct LayerSetup {
    std::vector<int> gate_layer;
    uint64_t allowed_mask[MAXK];
    uint8_t  allowed_bits[MAXK][MAX_WIRES];
    int      n_allowed[MAXK];
};

static LayerSetup build_layers(int N, int P, int K, int max_ad, const std::vector<int>& layer_sizes) {
    LayerSetup ls;
    memset(ls.allowed_mask, 0, sizeof(ls.allowed_mask));
    memset(ls.allowed_bits, 0, sizeof(ls.allowed_bits));
    memset(ls.n_allowed, 0, sizeof(ls.n_allowed));
    ls.gate_layer.assign(K, 1);

    if (!layer_sizes.empty()) {
        int sum = 0;
        for (int sz : layer_sizes) {
            if (sz < 0) {
                fprintf(stderr, "Error: negative layer size in --layer-sizes\n");
                exit(1);
            }
            sum += sz;
        }
        if (sum != K) {
            fprintf(stderr, "Error: sum(--layer-sizes) = %d != K = %d\n", sum, K);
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
        int rem  = K % eff_D;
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

static void upload_problem_constants(const HostProblem& P, const LayerSetup& ls,
                                     uint32_t** d_X10, uint32_t** d_AX10, uint32_t** d_Y10_red)
{
    CUDA_CHECK(cudaMemcpyToSymbol(c_allowed_mask, ls.allowed_mask, sizeof(ls.allowed_mask)));
    CUDA_CHECK(cudaMemcpyToSymbol(c_allowed_bits, ls.allowed_bits, sizeof(ls.allowed_bits)));
    CUDA_CHECK(cudaMemcpyToSymbol(c_n_allowed, ls.n_allowed, sizeof(ls.n_allowed)));

    if (P.N == 6) {
        uint64_t h_X[MAX_FIXED_EXT], h_AX[1 + MAX_FIXED_EXT], h_Y[MAXM];
        int h_AXpiv[1 + MAX_FIXED_EXT];
        memset(h_X, 0, sizeof(h_X));
        memset(h_AX, 0, sizeof(h_AX));
        memset(h_AXpiv, 0, sizeof(h_AXpiv));
        memset(h_Y, 0, sizeof(h_Y));
        for (int i = 0; i < P.n_ext; ++i) h_X[i] = P.X_ext[i].w[0];
        for (int b = 0; b < P.ax_nb; ++b) {
            h_AX[b] = P.AX_ext_basis[b].w[0];
            h_AXpiv[b] = P.AX_ext_piv[b];
        }
        for (int q = 0; q < P.M; ++q) h_Y[q] = P.Y_tt_red[q].w[0];
        CUDA_CHECK(cudaMemcpyToSymbol(c_X6, h_X, sizeof(h_X)));
        CUDA_CHECK(cudaMemcpyToSymbol(c_AX6, h_AX, sizeof(h_AX)));
        CUDA_CHECK(cudaMemcpyToSymbol(c_AXpiv6, h_AXpiv, sizeof(h_AXpiv)));
        CUDA_CHECK(cudaMemcpyToSymbol(c_Y6_red, h_Y, sizeof(h_Y)));
        CUDA_CHECK(cudaMemcpyToSymbol(c_n_ext6, &P.n_ext, sizeof(int)));
        CUDA_CHECK(cudaMemcpyToSymbol(c_ax_nb6, &P.ax_nb, sizeof(int)));
    } else if (P.N == 8) {
        uint64_t h_X[MAX_FIXED_EXT][4], h_AX[1 + MAX_FIXED_EXT][4], h_Y[MAXM][4];
        int h_AXpiv[1 + MAX_FIXED_EXT];
        memset(h_X, 0, sizeof(h_X));
        memset(h_AX, 0, sizeof(h_AX));
        memset(h_AXpiv, 0, sizeof(h_AXpiv));
        memset(h_Y, 0, sizeof(h_Y));
        for (int i = 0; i < P.n_ext; ++i) memcpy(h_X[i], P.X_ext[i].w, 32);
        for (int b = 0; b < P.ax_nb; ++b) {
            memcpy(h_AX[b], P.AX_ext_basis[b].w, 32);
            h_AXpiv[b] = P.AX_ext_piv[b];
        }
        for (int q = 0; q < P.M; ++q) memcpy(h_Y[q], P.Y_tt_red[q].w, 32);
        CUDA_CHECK(cudaMemcpyToSymbol(c_X8, h_X, sizeof(h_X)));
        CUDA_CHECK(cudaMemcpyToSymbol(c_AX8, h_AX, sizeof(h_AX)));
        CUDA_CHECK(cudaMemcpyToSymbol(c_AXpiv8, h_AXpiv, sizeof(h_AXpiv)));
        CUDA_CHECK(cudaMemcpyToSymbol(c_Y8_red, h_Y, sizeof(h_Y)));
        CUDA_CHECK(cudaMemcpyToSymbol(c_n_ext8, &P.n_ext, sizeof(int)));
        CUDA_CHECK(cudaMemcpyToSymbol(c_ax_nb8, &P.ax_nb, sizeof(int)));
    } else if (P.N == 10) {
        CUDA_CHECK(cudaMemcpyToSymbol(c_AXpiv10, P.AX_ext_piv, sizeof(int) * 11));
        uint32_t h_X[10 * 32], h_AX[11 * 32], h_Y[MAXM * 32];
        for (int i = 0; i < 10; ++i) memcpy(&h_X[i * 32], P.X[i].w, 128);
        for (int b = 0; b < 11; ++b) memcpy(&h_AX[b * 32], P.AX_ext_basis[b].w, 128);
        memset(h_Y, 0, sizeof(h_Y));
        for (int q = 0; q < P.M; ++q) memcpy(&h_Y[q * 32], P.Y_tt_red[q].w, 128);

        CUDA_CHECK(cudaMalloc(d_X10, sizeof(h_X)));
        CUDA_CHECK(cudaMalloc(d_AX10, sizeof(h_AX)));
        CUDA_CHECK(cudaMalloc(d_Y10_red, sizeof(h_Y)));
        CUDA_CHECK(cudaMemcpy(*d_X10, h_X, sizeof(h_X), cudaMemcpyHostToDevice));
        CUDA_CHECK(cudaMemcpy(*d_AX10, h_AX, sizeof(h_AX), cudaMemcpyHostToDevice));
        CUDA_CHECK(cudaMemcpy(*d_Y10_red, h_Y, sizeof(h_Y), cudaMemcpyHostToDevice));
    }
}

static uint64_t host_rand_mask(HostXoshiro& rng, const LayerSetup& ls, int j) {
    int n_al = ls.n_allowed[j];
    int nb = 1 + (int)rng.uniform((uint32_t)std::min(4, n_al));
    uint64_t m = 0ULL;
    for (int t = 0; t < nb; ++t) {
        m |= (1ULL << ls.allowed_bits[j][rng.uniform((uint32_t)n_al)]);
    }
    if (m == 0ULL) m = (1ULL << ls.allowed_bits[j][0]);
    return m;
}

static void init_chain_circuit(
    int cid, int N, int P_fixed, int K, const LayerSetup& ls,
    const std::vector<GatePair>& warm, HostXoshiro& rng,
    uint64_t* out_L, uint64_t* out_R)
{
    int n_ext = N + P_fixed;
    if (!warm.empty() && (int)warm.size() > P_fixed) {
        int Wsz = (int)warm.size() - P_fixed;
        if (Wsz == K + 1) {
            // Drop one suffix gate cycling chain_id % (K + 1) and shift higher wire refs down by 1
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
                    if (rng.next() & 1ULL) out_L[j] ^= (1ULL << b);
                    else                   out_R[j] ^= (1ULL << b);
                    if (out_L[j] == 0ULL) out_L[j] = (1ULL << ls.allowed_bits[j][0]);
                    if (out_R[j] == 0ULL || out_R[j] == out_L[j]) {
                        int b2 = ls.allowed_bits[j][ls.n_allowed[j] > 1 ? 1 : 0];
                        out_R[j] ^= (1ULL << b2);
                        if (out_R[j] == 0ULL) out_R[j] = (1ULL << ls.allowed_bits[j][0]);
                    }
                }
            }
        } else if (Wsz > K + 1) {
            std::vector<int> keep(Wsz);
            std::iota(keep.begin(), keep.end(), 0);
            for (int i = Wsz - 1; i > 0; --i)
                std::swap(keep[i], keep[rng.uniform((uint32_t)(i + 1))]);
            keep.resize(K);
            std::sort(keep.begin(), keep.end());
            std::vector<int> o2n(Wsz, -1);
            for (int j = 0; j < K; ++j) o2n[keep[j]] = j;
            for (int j = 0; j < K; ++j) {
                int old_j = keep[j];
                auto remap = [&](uint64_t mask) -> uint64_t {
                    uint64_t nm = mask & ((1ULL << n_ext) - 1ULL);
                    for (int p = 0; p < old_j; ++p) {
                        if (((mask >> (n_ext + p)) & 1ULL) && o2n[p] >= 0) {
                            nm |= (1ULL << (n_ext + o2n[p]));
                        }
                    }
                    nm &= ls.allowed_mask[j];
                    if (nm == 0ULL) nm = (1ULL << ls.allowed_bits[j][0]);
                    return nm;
                };
                out_L[j] = remap(warm[P_fixed + old_j].L);
                out_R[j] = remap(warm[P_fixed + old_j].R);
                if (out_L[j] == out_R[j]) {
                    out_R[j] ^= (1ULL << ls.allowed_bits[j][ls.n_allowed[j] > 1 ? 1 : 0]);
                    if (out_R[j] == 0ULL) out_R[j] = (1ULL << ls.allowed_bits[j][0]);
                }
            }
        } else {
            // Wsz < K: copy existing suffix and randomize remaining
            for (int j = 0; j < Wsz; ++j) {
                uint64_t nl = warm[P_fixed + j].L & ls.allowed_mask[j];
                uint64_t nr = warm[P_fixed + j].R & ls.allowed_mask[j];
                out_L[j] = nl ? nl : (1ULL << ls.allowed_bits[j][0]);
                out_R[j] = nr ? nr : (1ULL << ls.allowed_bits[j][0]);
                if (out_L[j] == out_R[j])
                    out_R[j] ^= (1ULL << ls.allowed_bits[j][ls.n_allowed[j] > 1 ? 1 : 0]);
                if (out_R[j] == 0ULL) out_R[j] = (1ULL << ls.allowed_bits[j][0]);
            }
            for (int j = Wsz; j < K; ++j) {
                out_L[j] = host_rand_mask(rng, ls, j);
                out_R[j] = host_rand_mask(rng, ls, j);
                if (out_L[j] == out_R[j])
                    out_R[j] ^= (1ULL << ls.allowed_bits[j][ls.n_allowed[j] > 1 ? 1 : 0]);
                if (out_R[j] == 0ULL) out_R[j] = (1ULL << ls.allowed_bits[j][0]);
            }
        }
    } else {
        for (int j = 0; j < K; ++j) {
            out_L[j] = host_rand_mask(rng, ls, j);
            out_R[j] = host_rand_mask(rng, ls, j);
            if (out_L[j] == out_R[j]) {
                out_R[j] ^= (1ULL << ls.allowed_bits[j][ls.n_allowed[j] > 1 ? 1 : 0]);
                if (out_R[j] == 0ULL) out_R[j] = (1ULL << ls.allowed_bits[j][0]);
            }
        }
    }
}

// ============================================================================
// Self-Test Suite (verifies GPU eval kernels match host GF(2) RREF bit-for-bit)
// ============================================================================

static int run_self_test() {
    printf("[SELF-TEST] Verifying host & GPU GF(2) RREF kernels on Dillon6, M4, Mul5, and fixed-prefix...\n");

    struct TestSpec {
        const char* prob;
        int P_fixed;
        int K;
        int max_ad;
    };
    TestSpec specs[5] = {
        {"Dillon6", 0, 10, 3},
        {"M4",      0,  9, 0},
        {"Mul5",    0, 12, 0},
        {"Dillon6", 7,  9, 2},
        {"M4",     15,  9, 1}
    };

    uint64_t *d_L = nullptr, *d_R = nullptr;
    int *d_e = nullptr, *d_r = nullptr, *d_w = nullptr;
    CUDA_CHECK(cudaMalloc(&d_L, sizeof(uint64_t) * MAXK));
    CUDA_CHECK(cudaMalloc(&d_R, sizeof(uint64_t) * MAXK));
    CUDA_CHECK(cudaMalloc(&d_e, sizeof(int)));
    CUDA_CHECK(cudaMalloc(&d_r, sizeof(int)));
    CUDA_CHECK(cudaMalloc(&d_w, sizeof(int)));

    int total_checks = 0;
    for (int s = 0; s < 5; ++s) {
        HostProblem P = build_problem(specs[s].prob, {}, 0);
        if (specs[s].P_fixed > 0) {
            HostXoshiro prng(777ULL + (uint64_t)s);
            LayerSetup pls = build_layers(P.N, 0, specs[s].P_fixed, 0, {});
            std::vector<GatePair> p_warm(specs[s].P_fixed);
            std::vector<uint64_t> pL(specs[s].P_fixed), pR(specs[s].P_fixed);
            init_chain_circuit(0, P.N, 0, specs[s].P_fixed, pls, {}, prng, pL.data(), pR.data());
            for (int j = 0; j < specs[s].P_fixed; ++j) p_warm[j] = {pL[j], pR[j]};
            P.apply_fixed_prefix(p_warm, specs[s].P_fixed);
        }
        LayerSetup ls = build_layers(P.N, specs[s].P_fixed, specs[s].K, specs[s].max_ad, {});
        int r_weight = 1 << (P.N - 1);

        uint32_t *d_X10 = nullptr, *d_AX10 = nullptr, *d_Y10 = nullptr;
        upload_problem_constants(P, ls, &d_X10, &d_AX10, &d_Y10);

        HostXoshiro rng(12345ULL + (uint64_t)s * 999ULL);
        for (int trial = 0; trial < 32; ++trial) {
            uint64_t h_L[MAXK], h_R[MAXK];
            memset(h_L, 0, sizeof(h_L));
            memset(h_R, 0, sizeof(h_R));
            init_chain_circuit(trial, P.N, specs[s].P_fixed, specs[s].K, ls, {}, rng, h_L, h_R);

            // Check max_ad constraint on host (for P=0)
            if (specs[s].P_fixed == 0 && specs[s].max_ad > 0) {
                int ad = compute_and_depth(P.N, specs[s].K, h_L, h_R);
                if (ad > specs[s].max_ad) {
                    fprintf(stderr, "FAIL: max_ad violated (%d > %d)\n", ad, specs[s].max_ad);
                    return 1;
                }
            }

            int hr = 0, hw = 0;
            int he = evaluate_host(P, h_L, h_R, specs[s].K, r_weight, &hr, &hw);

            CUDA_CHECK(cudaMemcpy(d_L, h_L, sizeof(uint64_t) * specs[s].K, cudaMemcpyHostToDevice));
            CUDA_CHECK(cudaMemcpy(d_R, h_R, sizeof(uint64_t) * specs[s].K, cudaMemcpyHostToDevice));

            if (P.N == 6) {
                selftest_eval64_kernel<<<1, 32>>>(d_L, d_R, specs[s].K, P.M, r_weight, d_e, d_r, d_w);
            } else if (P.N == 8) {
                selftest_eval256_kernel<<<1, 32>>>(d_L, d_R, specs[s].K, P.M, r_weight, d_e, d_r, d_w);
            } else {
                selftest_eval1024_kernel<<<1, 32>>>(d_X10, d_AX10, d_Y10,
                                                    d_L, d_R, specs[s].K, P.M, r_weight, d_e, d_r, d_w);
            }
            CUDA_CHECK(cudaGetLastError());
            CUDA_CHECK(cudaDeviceSynchronize());

            int ge = -1, gr = -1, gw = -1;
            CUDA_CHECK(cudaMemcpy(&ge, d_e, sizeof(int), cudaMemcpyDeviceToHost));
            CUDA_CHECK(cudaMemcpy(&gr, d_r, sizeof(int), cudaMemcpyDeviceToHost));
            CUDA_CHECK(cudaMemcpy(&gw, d_w, sizeof(int), cudaMemcpyDeviceToHost));

            if (ge != he || gr != hr || gw != hw) {
                fprintf(stderr,
                        "FAIL %s (P=%d) trial %d: host=(E=%d rdef=%d wt=%d) vs gpu=(E=%d rdef=%d wt=%d)\n",
                        specs[s].prob, specs[s].P_fixed, trial, he, hr, hw, ge, gr, gw);
                return 1;
            }
            ++total_checks;
        }

        if (d_X10) cudaFree(d_X10);
        if (d_AX10) cudaFree(d_AX10);
        if (d_Y10) cudaFree(d_Y10);
        printf("[SELF-TEST] PASS %s (P=%d K=%d max_ad=%d): 32/32 GPU vs Host RREF exact match!\n",
               specs[s].prob, specs[s].P_fixed, specs[s].K, specs[s].max_ad);
    }

    // Also test warm-start K+1 -> K gate drop remapping & synthetic exact circuit extraction
    {
        HostProblem P = build_problem("P3", {}, 0);
        uint64_t p3_L[6] = {1ULL<<0, 1ULL<<1, 1ULL<<0, 1ULL<<2, 1ULL<<1, 1ULL<<0};
        uint64_t p3_R[6] = {1ULL<<3, 1ULL<<3, 1ULL<<4, 1ULL<<3, 1ULL<<4, 1ULL<<5};
        int r = 0, w = 0;
        int e = evaluate_host(P, p3_L, p3_R, 6, 32, &r, &w);
        int ad = 0;
        bool ok = extract_verify_and_dump(P, p3_L, p3_R, 6, "", ad);
        if (e != 0 || r != 0 || w != 0 || !ok || ad != 1) {
            fprintf(stderr, "FAIL P3 exact extraction check (e=%d r=%d w=%d ok=%d ad=%d)\n",
                    e, r, w, (int)ok, ad);
            return 1;
        }
        printf("[SELF-TEST] PASS P3 exact GF(2) extraction + exhaustive 2^6 check (ad=%d)\n", ad);

        // Test P=2 fixed prefix on P3 exact 6-gate circuit
        HostProblem P2 = build_problem("P3", {}, 0);
        std::vector<GatePair> warm6(6);
        for (int j = 0; j < 6; ++j) warm6[j] = {p3_L[j], p3_R[j]};
        P2.apply_fixed_prefix(warm6, 2);
        int r2 = 0, w2 = 0;
        int e2 = evaluate_host(P2, p3_L + 2, p3_R + 2, 4, 32, &r2, &w2);
        if (e2 != 0 || r2 != 0 || w2 != 0) {
            fprintf(stderr, "FAIL P3 fixed-prefix P=2 check (e=%d r=%d w=%d)\n", e2, r2, w2);
            return 1;
        }
        printf("[SELF-TEST] PASS P3 fixed-prefix P=2 K=4 exact check\n");

        // Test K+1 -> K warmstart gate drop remapping validity (both P=0 and P=2)
        warm6[5].L |= (1ULL << 6); // reference gate 0
        LayerSetup ls5 = build_layers(6, 0, 5, 0, {});
        HostXoshiro wrng(42);
        for (int cid = 0; cid < 6; ++cid) {
            uint64_t oL[5], oR[5];
            init_chain_circuit(cid, 6, 0, 5, ls5, warm6, wrng, oL, oR);
            for (int j = 0; j < 5; ++j) {
                uint64_t max_m = (1ULL << (6 + j)) - 1ULL;
                if (oL[j] == 0ULL || oR[j] == 0ULL || oL[j] == oR[j] || oL[j] > max_m || oR[j] > max_m) {
                    fprintf(stderr, "FAIL warmstart remap bounds at cid=%d j=%d\n", cid, j);
                    return 1;
                }
            }
        }
        LayerSetup ls3p = build_layers(6, 2, 3, 0, {});
        for (int cid = 0; cid < 4; ++cid) {
            uint64_t oL[3], oR[3];
            init_chain_circuit(cid, 6, 2, 3, ls3p, warm6, wrng, oL, oR);
            for (int j = 0; j < 3; ++j) {
                uint64_t max_m = (1ULL << (6 + 2 + j)) - 1ULL;
                if (oL[j] == 0ULL || oR[j] == 0ULL || oL[j] == oR[j] || oL[j] > max_m || oR[j] > max_m) {
                    fprintf(stderr, "FAIL fixed-prefix warmstart remap bounds at cid=%d j=%d\n", cid, j);
                    return 1;
                }
            }
        }
        printf("[SELF-TEST] PASS warm-start K+1->K gate drop & wire shift check (P=0 and P=2)\n");
    }

    cudaFree(d_L); cudaFree(d_R); cudaFree(d_e); cudaFree(d_r); cudaFree(d_w);
    printf("[SELF-TEST] ALL %d KERNEL CHECKS + HOST VERIFICATION PASSED!\n", total_checks);
    return 0;
}

// ============================================================================
// CLI & Main Engine
// ============================================================================

static void print_usage(const char* prog) {
    printf(
        "Usage: %s [options]\n"
        "  --problem <name>          Dillon6, M3, P3, FullMul3, Custom6,\n"
        "                            M4, Mul4, FullMul4, P4, Custom8, Mul5, M5\n"
        "  --k <int>                 Number of free AND gates (1..%d)\n"
        "  --fixed-prefix <int>      Freeze first P gates from --warmstart (0..%d, default: 0)\n"
        "  --max-ad <int>            Max AND depth of suffix gates (0 = unconstrained)\n"
        "  --layer-sizes <csv>       Explicit suffix gate count per layer (e.g. 4,4,2)\n"
        "  --chains <int>            Parallel chains (default: 32768 N=6, 16384 N=8, 4096 N=10)\n"
        "  --steps-per-chunk <int>   SA steps per kernel chunk (default: 4096)\n"
        "  --seconds <double>        Wall-clock time limit (default: 60.0)\n"
        "  --warmstart <json>        Warm-start JSON circuit path\n"
        "  --lut-hex <csv>           Comma-separated hex LUT for Custom6/Custom8\n"
        "  --lut-file <json>         JSON integer array LUT (or circuit JSON with \"lut\") for Custom6/Custom8\n"
        "  --m <int>                 Output bit count override for Custom6/Custom8\n"
        "  --t-min <double>          Min temperature (default: 1.0 * (1<<N)/64)\n"
        "  --t-max <double>          Max temperature (default: 40.0 * (1<<N)/64)\n"
        "  --r-weight <int>          Rank defect weight (default: 1<<(N-1))\n"
        "  --restart-steps <int>     Periodic re-heat/restart interval (default: 200000)\n"
        "  --no-restart              Revert to chain best instead of cold restart\n"
        "  --seed <uint64>           RNG seed (default: 20261225)\n"
        "  --out <json>              Output JSON path when exact circuit found\n"
        "  --bench                   Run fixed-chunk benchmark and report evals/sec\n"
        "  --bench-chunks <int>      Chunks to run in --bench mode (default: 10)\n"
        "  --self-test               Run GPU vs Host exact RREF verification suite\n",
        prog, MAXK, MAX_FIXED);
}

int main(int argc, char** argv) {
    std::string problem = "Dillon6";
    int K = -1;
    int fixed_prefix = 0;
    int max_ad = 0;
    std::vector<int> layer_sizes;
    int chains = -1;
    int steps_per_chunk = 4096;
    double seconds = 60.0;
    std::string warm_path;
    std::string lut_hex;
    std::string lut_file;
    int custom_m = 0;
    bool has_t_min = false, has_t_max = false, has_r_weight = false;
    double t_min_arg = 0.0, t_max_arg = 0.0;
    int r_weight_arg = 0;
    int restart_steps = 200000;
    bool no_restart = false;
    uint64_t seed = 20261225ULL;
    std::string out_json;
    bool bench_mode = false;
    int bench_chunks = 10;
    bool self_test = false;

    for (int i = 1; i < argc; ++i) {
        std::string arg = argv[i];
        auto need_val = [&](const char* flag) -> const char* {
            if (i + 1 >= argc) {
                fprintf(stderr, "Error: %s requires a value\n", flag);
                exit(1);
            }
            return argv[++i];
        };
        if (arg == "--help" || arg == "-h") { print_usage(argv[0]); return 0; }
        else if (arg == "--problem") problem = need_val("--problem");
        else if (arg == "--k") K = atoi(need_val("--k"));
        else if (arg == "--fixed-prefix") fixed_prefix = atoi(need_val("--fixed-prefix"));
        else if (arg == "--max-ad") max_ad = atoi(need_val("--max-ad"));
        else if (arg == "--layer-sizes") {
            std::stringstream ss(need_val("--layer-sizes"));
            std::string tok;
            while (std::getline(ss, tok, ',')) {
                if (!tok.empty()) layer_sizes.push_back(atoi(tok.c_str()));
            }
        }
        else if (arg == "--chains") chains = atoi(need_val("--chains"));
        else if (arg == "--steps-per-chunk") steps_per_chunk = atoi(need_val("--steps-per-chunk"));
        else if (arg == "--seconds") seconds = atof(need_val("--seconds"));
        else if (arg == "--warmstart") warm_path = need_val("--warmstart");
        else if (arg == "--lut-hex") lut_hex = need_val("--lut-hex");
        else if (arg == "--lut-file") lut_file = need_val("--lut-file");
        else if (arg == "--m") custom_m = atoi(need_val("--m"));
        else if (arg == "--t-min") { t_min_arg = atof(need_val("--t-min")); has_t_min = true; }
        else if (arg == "--t-max") { t_max_arg = atof(need_val("--t-max")); has_t_max = true; }
        else if (arg == "--r-weight") { r_weight_arg = atoi(need_val("--r-weight")); has_r_weight = true; }
        else if (arg == "--restart-steps") restart_steps = atoi(need_val("--restart-steps"));
        else if (arg == "--no-restart") no_restart = true;
        else if (arg == "--seed") seed = strtoull(need_val("--seed"), nullptr, 10);
        else if (arg == "--out") out_json = need_val("--out");
        else if (arg == "--bench") bench_mode = true;
        else if (arg == "--bench-chunks") bench_chunks = atoi(need_val("--bench-chunks"));
        else if (arg == "--self-test") self_test = true;
        else {
            fprintf(stderr, "Error: unknown argument '%s'\n", arg.c_str());
            print_usage(argv[0]);
            return 1;
        }
    }

    if (self_test) {
        return run_self_test();
    }

    if (fixed_prefix < 0 || fixed_prefix > MAX_FIXED) {
        fprintf(stderr, "Error: --fixed-prefix=%d must be in [0..%d]\n", fixed_prefix, MAX_FIXED);
        return 1;
    }

    std::vector<int> custom_lut;
    if (!lut_file.empty()) custom_lut = parse_int_list_file(lut_file);
    else if (!lut_hex.empty()) custom_lut = parse_lut_hex(lut_hex);
    else if ((problem == "Custom6" || problem == "Custom8") && !warm_path.empty()) {
        custom_lut = load_lut_from_warm_json(warm_path);
    }

    HostProblem P = build_problem(problem, custom_lut, custom_m);

    if (fixed_prefix > 0 && P.N == 10) {
        fprintf(stderr, "Error: --fixed-prefix > 0 is not supported for N=10 (kernel_1024_warp)\n");
        return 1;
    }
    if (fixed_prefix > 0 && warm_path.empty()) {
        fprintf(stderr, "Error: --fixed-prefix %d requires --warmstart <json>\n", fixed_prefix);
        return 1;
    }

    if (K < 0) {
        if (P.N == 6) K = 10;
        else if (P.N == 8) K = 9;
        else K = 12;
    }
    if (K < 1 || K > MAXK) {
        fprintf(stderr, "Error: --k=%d must be in [1..%d]\n", K, MAXK);
        return 1;
    }
    if (chains <= 0) {
        if (P.N == 6) chains = 32768;
        else if (P.N == 8) chains = 16384;
        else chains = 4096;
    }
    if (steps_per_chunk <= 0) steps_per_chunk = 4096;

    double scale = (double)(1 << P.N) / 64.0;
    float T_min = (float)(has_t_min ? t_min_arg : (1.0 * scale));
    float T_max = (float)(has_t_max ? t_max_arg : (40.0 * scale));
    if (T_min <= 0.0f) T_min = 0.01f;
    if (T_max < T_min) T_max = T_min;
    float log_T_ratio = logf(T_max / T_min);
    int r_weight = has_r_weight ? r_weight_arg : (1 << (P.N - 1));

    std::vector<GatePair> warm = load_warm_json(warm_path);
    if (fixed_prefix > 0) {
        P.apply_fixed_prefix(warm, fixed_prefix);
    }
    LayerSetup ls = build_layers(P.N, fixed_prefix, K, max_ad, layer_sizes);

    int warm_mode = 0; // 0 = cold, 1 = warm with restarts, 2 = revert to best (--no-restart)
    if (no_restart) warm_mode = 2;
    else if (!warm.empty() && (int)warm.size() > fixed_prefix) warm_mode = 1;

    uint32_t *d_X10 = nullptr, *d_AX10 = nullptr, *d_Y10_red = nullptr;
    upload_problem_constants(P, ls, &d_X10, &d_AX10, &d_Y10_red);

    // Initialize chain states on host
    size_t lr_bytes = (size_t)chains * MAXK * sizeof(uint64_t);
    size_t rng_bytes = (size_t)chains * 4 * sizeof(uint64_t);
    size_t int_bytes = (size_t)chains * sizeof(int);
    size_t step_bytes = (size_t)chains * sizeof(uint64_t);

    std::vector<uint64_t> h_L((size_t)chains * MAXK, 0ULL);
    std::vector<uint64_t> h_R((size_t)chains * MAXK, 0ULL);
    std::vector<uint64_t> h_rng((size_t)chains * 4, 0ULL);
    std::vector<int> h_cur_e(chains, -1), h_cur_r(chains, P.M), h_cur_w(chains, 1 << P.N);
    std::vector<int> h_best_e(chains, INT_MAX), h_best_r(chains, P.M), h_best_w(chains, 1 << P.N);
    std::vector<uint64_t> h_step(chains, 0ULL);

    for (int c = 0; c < chains; ++c) {
        HostXoshiro crng(seed + (uint64_t)c * 0x9e3779b97f4a7c15ULL + 12345ULL);
        init_chain_circuit(c, P.N, fixed_prefix, K, ls, warm, crng,
                           &h_L[(size_t)c * MAXK], &h_R[(size_t)c * MAXK]);
        for (int i = 0; i < 4; ++i) h_rng[(size_t)c * 4 + i] = crng.s[i];
    }

    uint64_t *d_L = nullptr, *d_R = nullptr, *d_best_L = nullptr, *d_best_R = nullptr;
    uint64_t *d_init_L = nullptr, *d_init_R = nullptr;
    int *d_cur_e = nullptr, *d_cur_r = nullptr, *d_cur_w = nullptr;
    int *d_best_e = nullptr, *d_best_r = nullptr, *d_best_w = nullptr;
    uint64_t *d_rng = nullptr, *d_step = nullptr;
    int *d_found_flag = nullptr;
    uint64_t *d_sol_L = nullptr, *d_sol_R = nullptr;
    unsigned long long *d_global_best_packed = nullptr, *d_total_evals = nullptr;

    CUDA_CHECK(cudaMalloc(&d_L, lr_bytes));
    CUDA_CHECK(cudaMalloc(&d_R, lr_bytes));
    CUDA_CHECK(cudaMalloc(&d_best_L, lr_bytes));
    CUDA_CHECK(cudaMalloc(&d_best_R, lr_bytes));
    CUDA_CHECK(cudaMalloc(&d_init_L, lr_bytes));
    CUDA_CHECK(cudaMalloc(&d_init_R, lr_bytes));
    CUDA_CHECK(cudaMalloc(&d_cur_e, int_bytes));
    CUDA_CHECK(cudaMalloc(&d_cur_r, int_bytes));
    CUDA_CHECK(cudaMalloc(&d_cur_w, int_bytes));
    CUDA_CHECK(cudaMalloc(&d_best_e, int_bytes));
    CUDA_CHECK(cudaMalloc(&d_best_r, int_bytes));
    CUDA_CHECK(cudaMalloc(&d_best_w, int_bytes));
    CUDA_CHECK(cudaMalloc(&d_rng, rng_bytes));
    CUDA_CHECK(cudaMalloc(&d_step, step_bytes));
    CUDA_CHECK(cudaMalloc(&d_found_flag, sizeof(int)));
    CUDA_CHECK(cudaMalloc(&d_sol_L, sizeof(uint64_t) * MAXK));
    CUDA_CHECK(cudaMalloc(&d_sol_R, sizeof(uint64_t) * MAXK));
    CUDA_CHECK(cudaMalloc(&d_global_best_packed, sizeof(unsigned long long)));
    CUDA_CHECK(cudaMalloc(&d_total_evals, sizeof(unsigned long long)));

    CUDA_CHECK(cudaMemcpy(d_L, h_L.data(), lr_bytes, cudaMemcpyHostToDevice));
    CUDA_CHECK(cudaMemcpy(d_R, h_R.data(), lr_bytes, cudaMemcpyHostToDevice));
    CUDA_CHECK(cudaMemcpy(d_best_L, h_L.data(), lr_bytes, cudaMemcpyHostToDevice));
    CUDA_CHECK(cudaMemcpy(d_best_R, h_R.data(), lr_bytes, cudaMemcpyHostToDevice));
    CUDA_CHECK(cudaMemcpy(d_init_L, h_L.data(), lr_bytes, cudaMemcpyHostToDevice));
    CUDA_CHECK(cudaMemcpy(d_init_R, h_R.data(), lr_bytes, cudaMemcpyHostToDevice));
    CUDA_CHECK(cudaMemcpy(d_cur_e, h_cur_e.data(), int_bytes, cudaMemcpyHostToDevice));
    CUDA_CHECK(cudaMemcpy(d_cur_r, h_cur_r.data(), int_bytes, cudaMemcpyHostToDevice));
    CUDA_CHECK(cudaMemcpy(d_cur_w, h_cur_w.data(), int_bytes, cudaMemcpyHostToDevice));
    CUDA_CHECK(cudaMemcpy(d_best_e, h_best_e.data(), int_bytes, cudaMemcpyHostToDevice));
    CUDA_CHECK(cudaMemcpy(d_best_r, h_best_r.data(), int_bytes, cudaMemcpyHostToDevice));
    CUDA_CHECK(cudaMemcpy(d_best_w, h_best_w.data(), int_bytes, cudaMemcpyHostToDevice));
    CUDA_CHECK(cudaMemcpy(d_rng, h_rng.data(), rng_bytes, cudaMemcpyHostToDevice));
    CUDA_CHECK(cudaMemcpy(d_step, h_step.data(), step_bytes, cudaMemcpyHostToDevice));

    int zero_int = 0;
    unsigned long long zero_ull = 0ULL;
    unsigned long long init_packed = ULLONG_MAX;
    CUDA_CHECK(cudaMemcpy(d_found_flag, &zero_int, sizeof(int), cudaMemcpyHostToDevice));
    CUDA_CHECK(cudaMemcpy(d_total_evals, &zero_ull, sizeof(unsigned long long), cudaMemcpyHostToDevice));
    CUDA_CHECK(cudaMemcpy(d_global_best_packed, &init_packed, sizeof(unsigned long long), cudaMemcpyHostToDevice));

    printf("[START] problem=%s N=%d M=%d P=%d K=%d (total=%d ax_nb=%d) max_ad=%d chains=%d steps_per_chunk=%d "
           "T=[%.2f,%.2f] r_weight=%d restart_steps=%d warm_mode=%d%s\n",
           P.name.c_str(), P.N, P.M, fixed_prefix, K, fixed_prefix + K, P.ax_nb,
           (!layer_sizes.empty() ? (int)layer_sizes.size() : max_ad),
           chains, steps_per_chunk, T_min, T_max, r_weight, restart_steps, warm_mode,
           bench_mode ? " [BENCH]" : "");
    fflush(stdout);

    auto t0 = std::chrono::steady_clock::now();
    int chunk = 0;
    int found = 0;
    unsigned long long total_evals = 0ULL;
    int best_e = INT_MAX, best_r = P.M, best_w = 1 << P.N;

    while (true) {
        auto now = std::chrono::steady_clock::now();
        double elapsed = std::chrono::duration<double>(now - t0).count();
        if (bench_mode) {
            if (chunk >= bench_chunks) break;
        } else {
            if (found || elapsed >= seconds) break;
        }

        if (P.N == 6) {
            int grid = (chains + BLOCK_64 - 1) / BLOCK_64;
            kernel_64<<<grid, BLOCK_64>>>(
                chains, K, P.M, r_weight, steps_per_chunk, restart_steps, warm_mode,
                T_min, log_T_ratio, bench_mode,
                d_L, d_R, d_best_L, d_best_R, d_init_L, d_init_R,
                d_cur_e, d_cur_r, d_cur_w, d_best_e, d_best_r, d_best_w,
                d_rng, d_step, d_found_flag, d_sol_L, d_sol_R,
                d_global_best_packed, d_total_evals);
        } else if (P.N == 8) {
            int grid = (chains + BLOCK_256 - 1) / BLOCK_256;
            kernel_256<<<grid, BLOCK_256>>>(
                chains, K, P.M, r_weight, steps_per_chunk, restart_steps, warm_mode,
                T_min, log_T_ratio, bench_mode,
                d_L, d_R, d_best_L, d_best_R, d_init_L, d_init_R,
                d_cur_e, d_cur_r, d_cur_w, d_best_e, d_best_r, d_best_w,
                d_rng, d_step, d_found_flag, d_sol_L, d_sol_R,
                d_global_best_packed, d_total_evals);
        } else {
            int grid = (chains + WARPS_1024 - 1) / WARPS_1024;
            kernel_1024_warp<<<grid, BLOCK_1024>>>(
                chains, K, P.M, r_weight, steps_per_chunk, restart_steps, warm_mode,
                T_min, log_T_ratio, bench_mode,
                d_X10, d_AX10, d_Y10_red,
                d_L, d_R, d_best_L, d_best_R, d_init_L, d_init_R,
                d_cur_e, d_cur_r, d_cur_w, d_best_e, d_best_r, d_best_w,
                d_rng, d_step, d_found_flag, d_sol_L, d_sol_R,
                d_global_best_packed, d_total_evals);
        }
        CUDA_CHECK(cudaGetLastError());
        CUDA_CHECK(cudaDeviceSynchronize());

        ++chunk;
        CUDA_CHECK(cudaMemcpy(&found, d_found_flag, sizeof(int), cudaMemcpyDeviceToHost));
        CUDA_CHECK(cudaMemcpy(&total_evals, d_total_evals, sizeof(unsigned long long), cudaMemcpyDeviceToHost));
        unsigned long long packed = ULLONG_MAX;
        CUDA_CHECK(cudaMemcpy(&packed, d_global_best_packed, sizeof(unsigned long long), cudaMemcpyDeviceToHost));
        if (packed != ULLONG_MAX) {
            best_e = (int)(packed >> 32);
            best_r = (int)((packed >> 16) & 0xFFFFULL);
            best_w = (int)(packed & 0xFFFFULL);
        }

        auto t_chunk = std::chrono::steady_clock::now();
        double dt = std::chrono::duration<double>(t_chunk - t0).count();
        double rate = (double)total_evals / std::max(dt, 1e-9);
        printf("[PROGRESS] chunk=%d elapsed=%.3fs total_evals=%llu evals_per_sec=%.2fM/s "
               "best_rdef=%d best_wt=%d best_E=%d\n",
               chunk, dt, total_evals, rate / 1e6, best_r, best_w, best_e);
        fflush(stdout);
    }

    auto t_end = std::chrono::steady_clock::now();
    double dt_total = std::chrono::duration<double>(t_end - t0).count();
    double final_rate = (double)total_evals / std::max(dt_total, 1e-9);

    if (found && !bench_mode) {
        uint64_t sol_L[MAXK], sol_R[MAXK];
        CUDA_CHECK(cudaMemcpy(sol_L, d_sol_L, sizeof(uint64_t) * K, cudaMemcpyDeviceToHost));
        CUDA_CHECK(cudaMemcpy(sol_R, d_sol_R, sizeof(uint64_t) * K, cudaMemcpyDeviceToHost));

        int hr = 0, hw = 0;
        int he = evaluate_host(P, sol_L, sol_R, K, r_weight, &hr, &hw);

        int total_K = fixed_prefix + K;
        std::vector<uint64_t> full_L(total_K), full_R(total_K);
        for (int j = 0; j < fixed_prefix; ++j) {
            full_L[j] = P.prefix_gates[j].L;
            full_R[j] = P.prefix_gates[j].R;
        }
        for (int j = 0; j < K; ++j) {
            full_L[fixed_prefix + j] = sol_L[j];
            full_R[fixed_prefix + j] = sol_R[j];
        }

        int ad = 0;
        bool ok = extract_verify_and_dump(P, full_L.data(), full_R.data(), total_K, out_json, ad);
        printf("[SOLVED!] problem=%s P=%d K=%d total_ANDs=%d and_depth=%d elapsed=%.3fs host_rdef=%d host_wt=%d "
               "host_E=%d exact=%d dumped=%s\n",
               P.name.c_str(), fixed_prefix, K, total_K, ad, dt_total, hr, hw, he, ok ? 1 : 0,
               out_json.empty() ? "(none)" : out_json.c_str());
        fflush(stdout);
        if (!ok || hr != 0) {
            fprintf(stderr, "ERROR: Host verification of GPU solution failed!\n");
            return 1;
        }
    }

    printf("[SUMMARY] problem=%s P=%d K=%d max_ad=%d chains=%d elapsed=%.3fs evals=%llu "
           "rate=%.2fM/s (%.0f evals/sec) solved=%d best_rdef=%d best_wt=%d best_E=%d\n",
           P.name.c_str(), fixed_prefix, K, (!layer_sizes.empty() ? (int)layer_sizes.size() : max_ad),
           chains, dt_total, total_evals, final_rate / 1e6, final_rate,
           found ? 1 : 0, best_r, best_w, best_e);
    fflush(stdout);

    if (d_X10) cudaFree(d_X10);
    if (d_AX10) cudaFree(d_AX10);
    if (d_Y10_red) cudaFree(d_Y10_red);
    cudaFree(d_L); cudaFree(d_R); cudaFree(d_best_L); cudaFree(d_best_R);
    cudaFree(d_init_L); cudaFree(d_init_R);
    cudaFree(d_cur_e); cudaFree(d_cur_r); cudaFree(d_cur_w);
    cudaFree(d_best_e); cudaFree(d_best_r); cudaFree(d_best_w);
    cudaFree(d_rng); cudaFree(d_step);
    cudaFree(d_found_flag); cudaFree(d_sol_L); cudaFree(d_sol_R);
    cudaFree(d_global_best_packed); cudaFree(d_total_evals);
    return 0;
}
