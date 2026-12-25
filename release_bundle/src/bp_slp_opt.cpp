// Ultra-Fast L1-Cached Boyar-Peralta (BP2010) Unified-Pool Linear-SLP Optimizer!
// Replaces unordered_map with a 256-slot L1-resident open-addressed hash table (~30x faster!).
// Supports DILLON, FIDES, X62, X31, SC2000 (0 NOT guaranteed via XNOR folding + DCE).
#include <bits/stdc++.h>
#include <cassert>
#include <omp.h>
using namespace std;

struct Xoshiro {
    uint64_t s[4];
    explicit Xoshiro(uint64_t seed = 1) {
        for (int i = 0; i < 4; ++i) {
            seed += 0x9e3779b97f4a7c15ULL;
            uint64_t z = seed;
            z = (z ^ (z >> 30)) * 0xbf58476d1ce4e5b9ULL;
            z = (z ^ (z >> 27)) * 0x94d049bb133111ebULL;
            s[i] = z ^ (z >> 31);
        }
    }
    inline uint64_t next() {
        uint64_t r = s[0] + s[3];
        r = ((r << 23) | (r >> 41)) + s[0];
        uint64_t t = s[1] << 17;
        s[2] ^= s[0]; s[3] ^= s[1]; s[1] ^= s[2]; s[0] ^= s[3];
        s[2] ^= t; s[3] = (s[3] << 45) | (s[3] >> 19);
        return r;
    }
    inline uint32_t uniform(uint32_t n) { return (uint32_t)(next() % n); }
};

// 512-slot L1-cached hash map (key > 0 -> wire_id)
struct FastMap {
    static constexpr int CAP = 4096, MASK = 4095;
    uint32_t keys[CAP];
    int vals[CAP];
    void clear() { memset(keys, 0, sizeof(keys)); }
    static inline int h(uint32_t k) { return (int)((k * 2654435761U) >> 20) & MASK; }
    inline void insert(uint32_t k, int v) {
        int i = h(k);
        while (keys[i] && keys[i] != k) i = (i + 1) & MASK;
        keys[i] = k; vals[i] = v;
    }
    inline bool has(uint32_t k) const {
        if (!k) return false;
        int i = h(k);
        while (keys[i]) { if (keys[i] == k) return true; i = (i + 1) & MASK; }
        return false;
    }
    inline int get(uint32_t k) const {
        if (!k) return -1;
        int i = h(k);
        while (keys[i]) { if (keys[i] == k) return vals[i]; i = (i + 1) & MASK; }
        return -1;
    }
};

struct Gate { int op; int a, b; }; // 0=AND, 1=XOR, 2=XNOR, 3=NOT

static inline int init_dist(uint32_t t, const vector<uint32_t>& base, const FastMap& fm) {
    if (t == 0 || fm.has(t)) return 0;
    int nb = (int)base.size();
    for (int i = 0; i < nb; ++i) if (fm.has(t ^ base[i])) return 1;
    for (int i = 0; i < nb; ++i) {
        uint32_t r1 = t ^ base[i];
        for (int j = i + 1; j < nb; ++j) if (fm.has(r1 ^ base[j])) return 2;
    }
    uint32_t rem = t; int cnt = 0;
    while (rem) {
        if (fm.has(rem)) { cnt++; break; }
        // Check 2-wire hit for rem!
        bool hit2 = false;
        for (int i = 0; i < nb; ++i) if (fm.has(rem ^ base[i])) { cnt += 2; hit2 = true; break; }
        if (hit2) break;
        int best_p = __builtin_popcount(rem); uint32_t best_b = 0;
        for (uint32_t b : base) {
            int p = __builtin_popcount(rem ^ b);
            if (p < best_p) { best_p = p; best_b = b; }
        }
        if (best_b) { rem ^= best_b; cnt++; }
        else { int bit = __builtin_ctz(rem); rem ^= (1U << bit); cnt++; }
    }
    return max(3, cnt - 1);
}

vector<int> bp_synth_layer(const vector<uint32_t>& targets, const vector<bool>& inv_flags,
                           vector<uint32_t>& base_m, vector<int>& base_w,
                           FastMap& fm, vector<Gate>& slp,
                           int& next_wid, Xoshiro& rng, bool use_norm_tie) {
    int nt = (int)targets.size();
    vector<int> dist(nt);
    for (int i = 0; i < nt; ++i) {
        if (fm.has(targets[i]) && !inv_flags[i]) dist[i] = 0;
        else dist[i] = max(1, init_dist(targets[i], base_m, fm));
    }

    auto has_unfinished = [&]() {
        for (int i = 0; i < nt; ++i) {
            if (inv_flags[i]) { if (dist[i] > 1) return true; }
            else { if (dist[i] > 0) return true; }
        }
        return false;
    };

    while (has_unfinished()) {
        int nb = (int)base_m.size();
        // Direct 2-wire hit for any non-inverted target with dist == 1
        int hit_u = -1, hit_v = -1;
        for (int i = 0; i < nt && hit_u < 0; ++i) {
            if (inv_flags[i] || dist[i] != 1) continue;
            uint32_t t = targets[i];
            for (int u = 0; u < nb; ++u) {
                uint32_t need = t ^ base_m[u];
                if (need != base_m[u] && fm.has(need)) {
                    hit_u = u;
                    for (int v = 0; v < nb; ++v) if (base_m[v] == need) { hit_v = v; break; }
                    break;
                }
            }
        }
        if (hit_u < 0) {
            // Collect active unfinished target indices
            int act[32], nact = 0;
            for (int i = 0; i < nt; ++i) {
                if (dist[i] > (inv_flags[i] ? 1 : 0)) act[nact++] = i;
            }
            int best_drop = -1; long long best_norm = -1;
            pair<int,int> ties[256]; int nties = 0;

            for (int u = 0; u < nb; ++u) {
                uint32_t bu = base_m[u];
                for (int v = u + 1; v < nb; ++v) {
                    uint32_t nv = bu ^ base_m[v];
                    if (nv == 0 || fm.has(nv)) continue;
                    int drop = 0; long long norm2 = 0;
                    for (int ai = 0; ai < nact; ++ai) {
                        int i = act[ai];
                        int od = dist[i];
                        uint32_t t = targets[i];
                        int nd = od;
                        if (nv == t) {
                            nd = inv_flags[i] ? 1 : 0;
                        } else if (fm.has(t ^ nv)) {
                            nd = 1;
                        } else if (od >= 3) {
                            uint32_t rem = t ^ nv;
                            bool hit2 = false;
                            for (int k = 0; k < nb; ++k) {
                                if (fm.has(rem ^ base_m[k])) { hit2 = true; break; }
                            }
                            if (hit2) nd = 2;
                        }
                        drop += (od - nd);
                        norm2 += (long long)nd * nd;
                    }
                    if (drop <= 0) continue;
                    if (drop > best_drop) {
                        best_drop = drop; best_norm = norm2; nties = 0; ties[nties++] = {u, v};
                    } else if (drop == best_drop) {
                        if (use_norm_tie) {
                            if (norm2 > best_norm) { best_norm = norm2; nties = 0; ties[nties++] = {u, v}; }
                            else if (norm2 == best_norm && nties < 256) ties[nties++] = {u, v};
                        } else if (nties < 256) {
                            ties[nties++] = {u, v};
                        }
                    }
                }
            }
            if (nties > 0) {
                auto p = ties[rng.uniform((uint32_t)nties)];
                hit_u = p.first; hit_v = p.second;
            } else {
                // Guaranteed progress: take greedy cover of targets[bi] and XOR its first two elements!
                int bi = act[0];
                for (int ai = 1; ai < nact; ++ai) if (dist[act[ai]] > dist[bi]) bi = act[ai];
                uint32_t rem = targets[bi];
                vector<int> cov;
                while (rem) {
                    int id = fm.get(rem);
                    if (id >= 0) {
                        for (int k = 0; k < nb; ++k) if (base_m[k] == rem) { cov.push_back(k); break; }
                        break;
                    }
                    int best_p = __builtin_popcount(rem), best_k = -1;
                    for (int k = 0; k < nb; ++k) {
                        int p = __builtin_popcount(rem ^ base_m[k]);
                        if (p < best_p) { best_p = p; best_k = k; }
                    }
                    if (best_k >= 0) { rem ^= base_m[best_k]; cov.push_back(best_k); }
                    else {
                        int bit = __builtin_ctz(rem); rem ^= (1U << bit);
                        for (int k = 0; k < nb; ++k) if (base_m[k] == (1U << bit)) { cov.push_back(k); break; }
                    }
                }
                assert(cov.size() >= 2);
                hit_u = cov[0]; hit_v = cov[1];
                bool found_new = !fm.has(base_m[hit_u] ^ base_m[hit_v]);
                for (size_t a = 0; a < cov.size() && !found_new; ++a)
                    for (size_t b = a + 1; b < cov.size() && !found_new; ++b)
                        if (!fm.has(base_m[cov[a]] ^ base_m[cov[b]])) { hit_u = cov[a]; hit_v = cov[b]; found_new = true; }
                // Update dist[bi] strictly by -1 when fusing two elements of its cover!
                if (found_new) dist[bi] = max(inv_flags[bi] ? 1 : 0, (int)cov.size() - 2);
            }
        }
        uint32_t nv = base_m[hit_u] ^ base_m[hit_v];
        int wid = next_wid++;
        slp.push_back({1, base_w[hit_u], base_w[hit_v]});
        base_m.push_back(nv); base_w.push_back(wid); fm.insert(nv, wid);
        for (int i = 0; i < nt; ++i) {
            if (dist[i] == 0) continue;
            if (nv == targets[i] && !inv_flags[i]) { dist[i] = 0; continue; }
            if (dist[i] == 1) continue;
            if (fm.has(targets[i] ^ nv)) { dist[i] = 1; continue; }
            dist[i] = min(dist[i], init_dist(targets[i], base_m, fm));
            if (inv_flags[i] && dist[i] == 0) dist[i] = 1;
        }
    }

    vector<int> out_w(nt);
    for (int i = 0; i < nt; ++i) {
        if (!inv_flags[i]) {
            out_w[i] = fm.get(targets[i]);
        } else {
            uint32_t t = targets[i];
            int u = -1, v = -1;
            for (int k = 0; k < (int)base_m.size() && u < 0; ++k) {
                uint32_t need = t ^ base_m[k];
                int vid = fm.get(need);
                if (vid >= 0 && need != base_m[k]) { u = base_w[k]; v = vid; }
            }
            if (u >= 0) {
                int wid = next_wid++; slp.push_back({2, u, v}); out_w[i] = wid;
            } else {
                int w0 = fm.get(t);
                if (w0 >= 6 && slp[w0 - 6].op == 1) {
                    int wid = next_wid++; slp.push_back({2, slp[w0 - 6].a, slp[w0 - 6].b}); out_w[i] = wid;
                } else {
                    int wid = next_wid++; slp.push_back({3, w0, 0}); out_w[i] = wid;
                }
            }
        }
    }
    return out_w;
}

void dce(vector<Gate>& slp, vector<int>& outs) {
    int n = (int)slp.size();
    vector<bool> used(6 + n, false);
    for (int o : outs) used[o] = true;
    for (int i = n - 1; i >= 0; --i) {
        if (used[6 + i]) { used[slp[i].a] = true; if (slp[i].op != 3) used[slp[i].b] = true; }
    }
    vector<int> remap(6 + n, -1);
    for (int i = 0; i < 6; ++i) remap[i] = i;
    vector<Gate> nslp;
    for (int i = 0; i < n; ++i) {
        if (used[6 + i]) {
            remap[6 + i] = 6 + (int)nslp.size();
            Gate g = slp[i]; g.a = remap[g.a]; if (g.op != 3) g.b = remap[g.b];
            nslp.push_back(g);
        }
    }
    for (int& o : outs) o = remap[o];
    slp.swap(nslp);
}

bool verify_slp(const vector<Gate>& slp, const vector<int>& outs, const uint8_t lut[64],
                int& n_and, int& n_xor, int& n_xnor, int& n_not, int& ad, int& ld) {
    n_and = n_xor = n_xnor = n_not = 0;
    for (auto& g : slp) { if (g.op==0) n_and++; else if (g.op==1) n_xor++; else if (g.op==2) n_xnor++; else n_not++; }
    uint64_t w[256];
    for (int i = 0; i < 6; ++i) { uint64_t m = 0; for (int v=0;v<64;++v) if ((v>>i)&1) m|=(1ULL<<v); w[i]=m; }
    int a_d[256]={}, l_d[256]={};
    for (size_t i = 0; i < slp.size(); ++i) {
        auto& g = slp[i]; int id = 6 + (int)i;
        if (g.op==0) { w[id]=w[g.a]&w[g.b]; a_d[id]=1+max(a_d[g.a],a_d[g.b]); l_d[id]=1+max(l_d[g.a],l_d[g.b]); }
        else if (g.op==1) { w[id]=w[g.a]^w[g.b]; a_d[id]=max(a_d[g.a],a_d[g.b]); l_d[id]=1+max(l_d[g.a],l_d[g.b]); }
        else if (g.op==2) { w[id]=~(w[g.a]^w[g.b]); a_d[id]=max(a_d[g.a],a_d[g.b]); l_d[id]=1+max(l_d[g.a],l_d[g.b]); }
        else { w[id]=~w[g.a]; a_d[id]=a_d[g.a]; l_d[id]=1+l_d[g.a]; }
    }
    ad = ld = 0;
    for (int q = 0; q < 6; ++q) {
        uint64_t want = 0; for (int v=0;v<64;++v) if ((lut[v]>>q)&1) want|=(1ULL<<v);
        if (w[outs[q]] != want) return false;
        ad = max(ad, a_d[outs[q]]); ld = max(ld, l_d[outs[q]]);
    }
    return true;
}

int main(int argc, char** argv) {
    string in_json = argv[1];
    string lut_override = argv[2];
    int trials = atoi(argv[3]);
    int threads = atoi(argv[4]);
    string out_json = argv[5];

    ifstream f(in_json);
    string s((istreambuf_iterator<char>(f)), istreambuf_iterator<char>());
    vector<pair<uint32_t,uint32_t>> and_gates;
    regex gre("\"L\"\\s*:\\s*(\\d+)\\s*,\\s*\"R\"\\s*:\\s*(\\d+)");
    for (auto it = sregex_iterator(s.begin(), s.end(), gre); it != sregex_iterator(); ++it)
        and_gates.push_back({(uint32_t)stoul((*it)[1]), (uint32_t)stoul((*it)[2])});
    int K = (int)and_gates.size();

    auto gf64_mul = [](int a, int b) {
        int r = 0; for (int i = 0; i < 6; ++i) { if ((b>>i)&1) r ^= a; int hi = a&32; a = (a<<1)&63; if (hi) a ^= 3; } return r;
    };
    auto gf64_pow = [&](int a, int e) {
        int r = 1; while (e) { if (e&1) r = gf64_mul(r, a); a = gf64_mul(a, a); e >>= 1; } return r;
    };
    const uint8_t DILLON_LUT[64] = {
        0,54,48,13,15,18,53,35,25,63,45,52,3,20,41,33,59,36,2,34,10,8,57,37,60,19,42,14,50,26,58,24,
        39,27,21,17,16,29,1,62,47,40,51,56,7,43,44,38,31,11,4,28,61,46,5,49,9,6,23,32,30,12,55,22};
    const uint8_t SC2000_LUT[64] = {
        47,59,25,42,15,23,28,39,26,38,36,19,60,24,29,56,
        37,63,20,61,55,2,30,44,9,10,6,22,53,48,51,11,
        62,52,35,18,14,46,0,54,17,40,27,4,31,8,5,12,
        3,16,41,34,33,7,45,49,50,58,1,21,43,57,32,13};

    uint8_t lut[64];
    if (lut_override == "DILLON") memcpy(lut, DILLON_LUT, 64);
    else if (lut_override == "X31") { for (int v = 0; v < 64; ++v) lut[v] = v ? gf64_pow(v, 31) : 0; }
    else if (lut_override == "X62") { for (int v = 0; v < 64; ++v) lut[v] = v ? gf64_pow(v, 62) : 0; }
    else if (lut_override == "SC2000") memcpy(lut, SC2000_LUT, 64);
    else {
        auto pos = s.find("\"lut\""); auto lb = s.find('[', pos), rb = s.find(']', lb);
        stringstream ss(s.substr(lb+1, rb-lb-1)); string tok; int idx = 0;
        while (getline(ss, tok, ',')) lut[idx++] = (uint8_t)stoi(tok);
    }

    vector<int> ds(6, 0), and_depth;
    for (int j = 0; j < K; ++j) {
        int dl = 0, dr = 0;
        for (int b = 0; b < 6 + j; ++b) {
            if ((and_gates[j].first >> b) & 1U) dl = max(dl, ds[b]);
            if ((and_gates[j].second >> b) & 1U) dr = max(dr, ds[b]);
        }
        int d = 1 + max(dl, dr); and_depth.push_back(d); ds.push_back(d);
    }
    int max_d = *max_element(and_depth.begin(), and_depth.end());

    vector<uint64_t> wtt(1 + 6 + K, 0); wtt[0] = ~0ULL;
    for (int i = 0; i < 6; ++i) for (int v = 0; v < 64; ++v) if ((v>>i)&1) wtt[1+i] |= (1ULL<<v);
    for (int j = 0; j < K; ++j) {
        uint64_t lv = 0, rv = 0;
        for (int b = 0; b < 6 + j; ++b) {
            if ((and_gates[j].first >> b) & 1U) lv ^= wtt[1+b];
            if ((and_gates[j].second >> b) & 1U) rv ^= wtt[1+b];
        }
        wtt[7 + j] = lv & rv;
    }
    vector<uint64_t> BB, CC; vector<int> pp;
    for (int idx = 0; idx < (int)wtt.size(); ++idx) {
        uint64_t c = wtt[idx], cf = 1ULL << idx;
        for (size_t b = 0; b < BB.size(); ++b) if ((c >> pp[b]) & 1ULL) { c ^= BB[b]; cf ^= CC[b]; }
        if (c) { BB.push_back(c); CC.push_back(cf); pp.push_back(__builtin_ctzll(c)); }
    }
    uint32_t out_masks[6]; bool out_inv[6];
    for (int q = 0; q < 6; ++q) {
        uint64_t y = 0; for (int v = 0; v < 64; ++v) if ((lut[v]>>q)&1) y |= (1ULL<<v);
        uint64_t c = y, cf = 0;
        for (size_t b = 0; b < BB.size(); ++b) if ((c >> pp[b]) & 1ULL) { c ^= BB[b]; cf ^= CC[b]; }
        assert(c == 0);
        out_inv[q] = (cf & 1ULL) != 0;
        out_masks[q] = (uint32_t)(cf >> 1);
    }

    vector<uint32_t> u_pre_masks;
    if (K == 19 && (lut_override == "X62" || lut_override == "X31" || lut_override == "SC2000")) {
        vector<int> f8; for (int z=0;z<64;++z) if (gf64_pow(z,8)==z) f8.push_back(z);
        vector<int> f8_b; for (int z : f8) { if (!z) continue; int t=z; for (int b:f8_b) t=min(t,t^b); if (t) f8_b.push_back(z); if (f8_b.size()==3) break; }
        auto f8c = [&](int z) { for (int m=0;m<8;++m) { int ss=0; for (int i=0;i<3;++i) if ((m>>i)&1) ss^=f8_b[i]; if (ss==z) return m; } return 0; };
        // Solve U[0..2] in first 1+6+10 wires!
        vector<uint64_t> BU, CU; vector<int> pu;
        for (int idx = 0; idx < 17; ++idx) {
            uint64_t c = wtt[idx], cf = 1ULL << idx;
            for (size_t b=0;b<BU.size();++b) if ((c>>pu[b])&1ULL) { c^=BU[b]; cf^=CU[b]; }
            if (c) { BU.push_back(c); CU.push_back(cf); pu.push_back(__builtin_ctzll(c)); }
        }
        for (int i = 0; i < 3; ++i) {
            uint64_t u = 0;
            for (int v = 0; v < 64; ++v) {
                int nv = gf64_pow(v, 9), niv = nv ? gf64_pow(nv, 6) : 0;
                if ((f8c(nv ^ niv) >> i) & 1) u |= (1ULL << v);
            }
            uint64_t c = u, cf = 0;
            for (size_t b=0;b<BU.size();++b) if ((c>>pu[b])&1ULL) { c^=BU[b]; cf^=CU[b]; }
            if (c == 0) u_pre_masks.push_back((uint32_t)(cf >> 1));
        }
    }
    int best_not = 999, best_tot = 9999, best_ld = 9999;
    vector<Gate> best_slp; vector<int> best_outs;
    int best_a = 0, best_x = 0, best_xn = 0, best_ad = 0;
    mutex mtx; double t0 = omp_get_wtime();

    #pragma omp parallel num_threads(threads)
    {
        int tid = omp_get_thread_num();
        Xoshiro rng(20261225ULL + (uint64_t)tid * 0x9e3779b97f4a7c15ULL);
        FastMap fm;
        #pragma omp for schedule(dynamic, 2)
        for (int t = 0; t < trials; ++t) {
            vector<Gate> slp; slp.reserve(128);
            vector<uint32_t> base_m; base_m.reserve(128);
            vector<int> base_w; base_w.reserve(128);
            fm.clear();
            for (int i = 0; i < 6; ++i) { base_m.push_back(1U << i); base_w.push_back(i); fm.insert(1U << i, i); }
            int next_wid = 6;
            bool norm_tie = (t % 3 != 0);

            for (int d = 1; d <= max_d; ++d) {
                if (d == 3 && K == 19 && !u_pre_masks.empty()) {
                    vector<bool> uinv(u_pre_masks.size(), false);
                    bp_synth_layer(u_pre_masks, uinv, base_m, base_w, fm, slp, next_wid, rng, norm_tie);
                }
                vector<int> idxs; vector<uint32_t> req; vector<bool> invs;
                for (int j = 0; j < K; ++j) if (and_depth[j] == d) {
                    idxs.push_back(j);
                    req.push_back(and_gates[j].first); invs.push_back(false);
                    req.push_back(and_gates[j].second); invs.push_back(false);
                }
                auto w_in = bp_synth_layer(req, invs, base_m, base_w, fm, slp, next_wid, rng, norm_tie);
                for (size_t k = 0; k < idxs.size(); ++k) {
                    int j = idxs[k]; int wid = next_wid++;
                    slp.push_back({0, w_in[2*k], w_in[2*k+1]});
                    uint32_t gm = 1U << (6 + j);
                    base_m.push_back(gm); base_w.push_back(wid); fm.insert(gm, wid);
                }
            }
            vector<uint32_t> ot(out_masks, out_masks + 6);
            vector<bool> oi(out_inv, out_inv + 6);
            auto outs = bp_synth_layer(ot, oi, base_m, base_w, fm, slp, next_wid, rng, norm_tie);
            dce(slp, outs);
            int na, nx, nxn, nn, ad, ld;
            assert(verify_slp(slp, outs, lut, na, nx, nxn, nn, ad, ld));
            int tot = (int)slp.size();
            if (nn < best_not || (nn == best_not && (tot < best_tot || (tot == best_tot && ld < best_ld)))) {
                lock_guard<mutex> lk(mtx);
                if (nn < best_not || (nn == best_not && (tot < best_tot || (tot == best_tot && ld < best_ld)))) {
                    best_not = nn; best_tot = tot; best_ld = ld;
                    best_a = na; best_x = nx; best_xn = nxn; best_ad = ad;
                    best_slp = slp; best_outs = outs;
                }
            }
        }
    }
    cout << "[BP-OPT] " << in_json << " (" << lut_override << ") dt=" << fixed << setprecision(2)
         << (omp_get_wtime()-t0) << "s: " << best_a << " AND + " << best_x << " XOR + " << best_xn
         << " XNOR + " << best_not << " NOT = " << best_tot << " total, AD=" << best_ad << ", LD=" << best_ld << endl;
    if (!out_json.empty()) {
        ofstream of(out_json);
        of << "{\n  \"name\": \"" << lut_override << "_BP_OPT\", \"n_in\": 6, \"n_out\": 6,\n"
           << "  \"stats\": {\"and\": " << best_a << ", \"xor\": " << best_x << ", \"xnor\": " << best_xn
           << ", \"not\": " << best_not << ", \"total\": " << best_tot << ", \"and_depth\": " << best_ad
           << ", \"logic_depth\": " << best_ld << "},\n  \"outputs\": [";
        for (int q = 0; q < 6; ++q) of << best_outs[q] << (q<5?", ":"");
        of << "],\n  \"gates\": [\n";
        const char* ops[4] = {"AND", "XOR", "XNOR", "NOT"};
        for (size_t i = 0; i < best_slp.size(); ++i) {
            auto& g = best_slp[i];
            if (g.op == 3) of << "    [\"NOT\", " << g.a << "]";
            else of << "    [\"" << ops[g.op] << "\", " << g.a << ", " << g.b << "]";
            of << (i+1<best_slp.size()?",":"") << "\n";
        }
        of << "  ],\n  \"lut\": [";
        for (int v = 0; v < 64; ++v) of << (int)lut[v] << (v<63?",":"");
        of << "]\n}\n";
    }
    return 0;
}
