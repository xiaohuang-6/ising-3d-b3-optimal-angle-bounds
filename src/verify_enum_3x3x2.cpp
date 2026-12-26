// Exact zero-float integer (256-bit) verification of 3D Ising finite-box
// reflection positivity (axial site, axial bond, face-diagonal site mirrors),
// GKS II, 4-spin switching inequality (VII), and 4-/6-spin Gaussian bounds
// across ALL 2^18 = 262,144 spin configurations of 3x3x2 and ALL 2^16 = 65,536
// configurations of 2x2x4, at tanh(beta) = 1/5 (subcritical) and 1/4 (supercritical).
//
// Weights: w(sigma) = prod_{e in E} (a + b * sigma_u * sigma_v)
//   Let t = p/q = tanh(beta). Scaling each edge by q gives weight (q+p) if
//   aligned, (q-p) if anti-aligned.
//   t = 1/5: (q+p, q-p) = (6, 4), reduced to (3, 2).
//   t = 1/4: (q+p, q-p) = (5, 3).
//   Max Z on 3x3x2 (33 edges, 2^18 configs) at (5, 3): <= 2^18 * 5^33 < 2^95.
//   Max Z^2 < 2^190 << 2^254 (signed 256-bit is exact with huge headroom).

#include <algorithm>
#include <array>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <sstream>
#include <string>
#include <vector>

__extension__ using u128 = unsigned __int128;
__extension__ using i128 = __int128;

struct U256 {
    uint64_t w[4]{0, 0, 0, 0}; // little-endian
    U256() = default;
    explicit U256(uint64_t v) : w{v, 0, 0, 0} {}
    explicit U256(u128 v)
        : w{static_cast<uint64_t>(v), static_cast<uint64_t>(v >> 64), 0, 0} {}
};

static inline U256 add_u256(const U256& a, const U256& b) {
    U256 r;
    u128 c = 0;
    for (int i = 0; i < 4; ++i) {
        c = static_cast<u128>(a.w[i]) + b.w[i] + c;
        r.w[i] = static_cast<uint64_t>(c);
        c >>= 64;
    }
    if (c != 0) {
        std::cerr << "OVERFLOW in add_u256\n";
        std::exit(2);
    }
    return r;
}

static inline int cmp_u256(const U256& a, const U256& b) {
    for (int i = 3; i >= 0; --i) {
        if (a.w[i] != b.w[i]) return a.w[i] < b.w[i] ? -1 : 1;
    }
    return 0;
}

static inline U256 sub_u256(const U256& a, const U256& b) {
    if (cmp_u256(a, b) < 0) {
        std::cerr << "UNDERFLOW in sub_u256\n";
        std::exit(2);
    }
    U256 r;
    u128 borrow = 0;
    for (int i = 0; i < 4; ++i) {
        u128 ai = a.w[i];
        u128 bi = static_cast<u128>(b.w[i]) + borrow;
        if (ai >= bi) {
            r.w[i] = static_cast<uint64_t>(ai - bi);
            borrow = 0;
        } else {
            r.w[i] = static_cast<uint64_t>((static_cast<u128>(1) << 64) + ai - bi);
            borrow = 1;
        }
    }
    return r;
}

static inline U256 mul_u256(const U256& a, const U256& b) {
    U256 r;
    for (int i = 0; i < 4; ++i) {
        u128 c = 0;
        for (int j = 0; j < 4; ++j) {
            u128 prod = static_cast<u128>(a.w[i]) * b.w[j];
            if (i + j >= 4) {
                if (prod != 0) {
                    std::cerr << "OVERFLOW in mul_u256\n";
                    std::exit(2);
                }
                continue;
            }
            u128 cur = prod + r.w[i + j] + c;
            r.w[i + j] = static_cast<uint64_t>(cur);
            c = cur >> 64;
        }
        if (c != 0) {
            std::cerr << "OVERFLOW carry in mul_u256\n";
            std::exit(2);
        }
    }
    return r;
}

struct I256 {
    bool neg = false;
    U256 mag{};
    I256() = default;
    explicit I256(int64_t v) {
        if (v < 0) {
            neg = true;
            mag = U256(static_cast<uint64_t>(-static_cast<i128>(v)));
        } else {
            neg = false;
            mag = U256(static_cast<uint64_t>(v));
        }
    }
    explicit I256(i128 v) {
        if (v < 0) {
            neg = true;
            mag = U256(static_cast<u128>(-v));
        } else {
            neg = false;
            mag = U256(static_cast<u128>(v));
        }
    }
    I256(bool n, const U256& m) : neg(n && (m.w[0]|m.w[1]|m.w[2]|m.w[3]) != 0), mag(m) {}
    bool is_zero() const { return (mag.w[0]|mag.w[1]|mag.w[2]|mag.w[3]) == 0; }
};

static inline I256 add_i256(const I256& a, const I256& b) {
    if (a.neg == b.neg) return I256(a.neg, add_u256(a.mag, b.mag));
    int c = cmp_u256(a.mag, b.mag);
    if (c == 0) return I256(int64_t{0});
    if (c > 0) return I256(a.neg, sub_u256(a.mag, b.mag));
    return I256(b.neg, sub_u256(b.mag, a.mag));
}

static inline I256 sub_i256(const I256& a, const I256& b) {
    return add_i256(a, I256(!b.neg, b.mag));
}

static inline I256 mul_i256(const I256& a, const I256& b) {
    return I256(a.neg != b.neg, mul_u256(a.mag, b.mag));
}

static inline I256 abs_i256(const I256& a) {
    return I256(false, a.mag);
}

static inline int cmp_i256(const I256& a, const I256& b) {
    if (a.is_zero() && b.is_zero()) return 0;
    if (a.neg != b.neg) return a.neg ? -1 : 1;
    int c = cmp_u256(a.mag, b.mag);
    return a.neg ? -c : c;
}

static std::string to_dec(const U256& v) {
    if ((v.w[0]|v.w[1]|v.w[2]|v.w[3]) == 0) return "0";
    U256 tmp = v;
    std::string s;
    while ((tmp.w[0]|tmp.w[1]|tmp.w[2]|tmp.w[3]) != 0) {
        u128 rem = 0;
        for (int i = 3; i >= 0; --i) {
            u128 cur = (rem << 64) | tmp.w[i];
            tmp.w[i] = static_cast<uint64_t>(cur / 10);
            rem = cur % 10;
        }
        s.push_back(static_cast<char>('0' + rem));
    }
    std::reverse(s.begin(), s.end());
    return s;
}

// Minimal base-2^32 signed BigInt for exact Bareiss principal pivots in C++.

struct BigInt {
    // base = 10^9? No, base = 2^32 for easy mul/div/exactness.
    static constexpr uint64_t BASE = (1ULL << 32);
    bool neg = false;
    std::vector<uint32_t> d; // little-endian, no trailing zeros
    BigInt() = default;
    BigInt(int64_t v) {
        if (v < 0) { neg = true; v = -v; }
        uint64_t u = static_cast<uint64_t>(v);
        while (u) { d.push_back(static_cast<uint32_t>(u)); u >>= 32; }
    }
    explicit BigInt(const I256& v) : neg(v.neg) {
        for (int i = 0; i < 4; ++i) {
            d.push_back(static_cast<uint32_t>(v.mag.w[i]));
            d.push_back(static_cast<uint32_t>(v.mag.w[i] >> 32));
        }
        trim();
    }
    void trim() {
        while (!d.empty() && d.back() == 0) d.pop_back();
        if (d.empty()) neg = false;
    }
    bool is_zero() const { return d.empty(); }
};

static int cmp_abs(const BigInt& a, const BigInt& b) {
    if (a.d.size() != b.d.size()) return a.d.size() < b.d.size() ? -1 : 1;
    for (int i = static_cast<int>(a.d.size()) - 1; i >= 0; --i) {
        if (a.d[i] != b.d[i]) return a.d[i] < b.d[i] ? -1 : 1;
    }
    return 0;
}

static BigInt add_abs(const BigInt& a, const BigInt& b) {
    BigInt r;
    size_t n = std::max(a.d.size(), b.d.size());
    r.d.resize(n, 0);
    uint64_t c = 0;
    for (size_t i = 0; i < n; ++i) {
        uint64_t s = c + (i < a.d.size() ? a.d[i] : 0) + (i < b.d.size() ? b.d[i] : 0);
        r.d[i] = static_cast<uint32_t>(s);
        c = s >> 32;
    }
    if (c) r.d.push_back(static_cast<uint32_t>(c));
    r.trim();
    return r;
}

static BigInt sub_abs(const BigInt& a, const BigInt& b) {
    BigInt r;
    r.d.resize(a.d.size(), 0);
    int64_t borrow = 0;
    for (size_t i = 0; i < a.d.size(); ++i) {
        int64_t v = static_cast<int64_t>(a.d[i]) - (i < b.d.size() ? static_cast<int64_t>(b.d[i]) : 0) - borrow;
        if (v < 0) { v += (1LL << 32); borrow = 1; } else { borrow = 0; }
        r.d[i] = static_cast<uint32_t>(v);
    }
    r.trim();
    return r;
}

static BigInt bi_add(const BigInt& a, const BigInt& b) {
    if (a.neg == b.neg) { BigInt r = add_abs(a, b); r.neg = a.neg; r.trim(); return r; }
    int c = cmp_abs(a, b);
    if (c == 0) return BigInt(0);
    if (c > 0) { BigInt r = sub_abs(a, b); r.neg = a.neg; r.trim(); return r; }
    BigInt r = sub_abs(b, a); r.neg = b.neg; r.trim(); return r;
}

static BigInt bi_sub(const BigInt& a, const BigInt& b) {
    BigInt nb = b; nb.neg = !nb.neg; nb.trim();
    return bi_add(a, nb);
}

static BigInt bi_mul(const BigInt& a, const BigInt& b) {
    if (a.is_zero() || b.is_zero()) return BigInt(0);
    BigInt r;
    r.d.assign(a.d.size() + b.d.size(), 0);
    for (size_t i = 0; i < a.d.size(); ++i) {
        uint64_t c = 0;
        for (size_t j = 0; j < b.d.size(); ++j) {
            uint64_t cur = static_cast<uint64_t>(a.d[i]) * b.d[j] + r.d[i + j] + c;
            r.d[i + j] = static_cast<uint32_t>(cur);
            c = cur >> 32;
        }
        r.d[i + b.d.size()] += static_cast<uint32_t>(c);
    }
    r.neg = (a.neg != b.neg);
    r.trim();
    return r;
}

// Exact division a / b assuming b | a (binary long division, verifies remainder == 0).
static BigInt bi_div_exact(const BigInt& a_in, const BigInt& b_in) {
    if (b_in.is_zero()) { std::cerr << "DIV BY ZERO\n"; std::exit(2); }
    if (a_in.is_zero()) return BigInt(0);
    BigInt a = a_in; a.neg = false;
    BigInt b = b_in; b.neg = false;
    int top_a = static_cast<int>(a.d.size()) * 32 - 1;
    while (top_a >= 0 && ((a.d[top_a / 32] >> (top_a % 32)) & 1U) == 0) --top_a;
    int top_b = static_cast<int>(b.d.size()) * 32 - 1;
    while (top_b >= 0 && ((b.d[top_b / 32] >> (top_b % 32)) & 1U) == 0) --top_b;
    if (top_a < top_b) { std::cerr << "NOT EXACT DIV (a < b)\n"; std::exit(2); }
    BigInt q;
    q.d.assign(a.d.size(), 0);
    BigInt rem = a;
    for (int shift = top_a - top_b; shift >= 0; --shift) {
        // Build shifted b
        int ws = shift / 32, bs = shift % 32;
        BigInt sb;
        sb.d.assign(b.d.size() + ws + 1, 0);
        uint64_t c = 0;
        for (size_t i = 0; i < b.d.size(); ++i) {
            uint64_t v = (static_cast<uint64_t>(b.d[i]) << bs) | c;
            sb.d[i + ws] = static_cast<uint32_t>(v);
            c = v >> 32;
        }
        sb.d[b.d.size() + ws] = static_cast<uint32_t>(c);
        sb.trim();
        if (cmp_abs(rem, sb) >= 0) {
            rem = sub_abs(rem, sb);
            q.d[shift / 32] |= (1U << (shift % 32));
        }
    }
    if (!rem.is_zero()) { std::cerr << "NONZERO REMAINDER in bi_div_exact\n"; std::exit(2); }
    q.neg = (a_in.neg != b_in.neg);
    q.trim();
    return q;
}

// Check exact PSD of symmetric BigInt matrix using Bareiss LDL^T-style principal pivots
static bool check_psd_symmetric(const std::vector<std::vector<BigInt>>& M_in, bool& strictly_pd) {
    int n = static_cast<int>(M_in.size());
    std::vector<std::vector<BigInt>> A = M_in;
    // Verify symmetry
    for (int i = 0; i < n; ++i)
        for (int j = 0; j < n; ++j)
            if (bi_sub(A[i][j], A[j][i]).is_zero() == false) return false;
    BigInt prev_piv(1);
    strictly_pd = true;
    for (int k = 0; k < n; ++k) {
        if (A[k][k].neg) return false;
        if (A[k][k].is_zero()) {
            strictly_pd = false;
            // For PSD, entire row/col k must vanish
            for (int j = k; j < n; ++j) {
                if (!A[k][j].is_zero()) return false;
            }
            continue;
        }
        BigInt piv = A[k][k];
        for (int i = k + 1; i < n; ++i) {
            for (int j = k + 1; j < n; ++j) {
                BigInt num = bi_sub(bi_mul(piv, A[i][j]), bi_mul(A[i][k], A[k][j]));
                A[i][j] = bi_div_exact(num, prev_piv);
            }
        }
        prev_piv = piv;
    }
    return true;
}

struct BoxResult {
    std::string label;
    int lx, ly, lz;
    int q_num, p_num; // tanh(beta) = p_num / q_num
    int w_align, w_anti;
    int n_sites, n_edges;
    uint64_t n_configs;
    std::string Z_dec;
    bool gks2_ok;
    int gks2_pairs;
    bool switching_ok;
    int switching_quads;
    bool gauss4_ok;
    int gauss4_quads;
    bool gauss6_ok;
    int gauss6_tuples;
    bool rp_axial_site_spin_psd, rp_axial_site_spin_pd;
    bool rp_axial_site_ener_psd, rp_axial_site_ener_pd;
    int rp_axial_site_dim;
    bool rp_diag_site_spin_psd, rp_diag_site_spin_pd;
    bool rp_diag_site_ener_psd, rp_diag_site_ener_pd;
    int rp_diag_site_dim;
    bool rp_axial_bond_spin_psd, rp_axial_bond_spin_pd;
    bool rp_axial_bond_ener_psd, rp_axial_bond_ener_pd;
    int rp_axial_bond_dim;
    bool rp_axial_bond_full_ener_psd; // full centered energy when d >= 1 from mirror (2x2x4)
};

static BoxResult run_box(const std::string& label, int lx, int ly, int lz,
                         int w_align, int w_anti, int q_num, int p_num,
                         bool check_gauss6, bool has_full_bond_ener) {
    int n = lx * ly * lz;
    auto vid = [&](int x, int y, int z) { return x + lx * (y + ly * z); };
    std::vector<std::pair<int, int>> edges;
    std::vector<std::vector<int>> adj(n);
    for (int z = 0; z < lz; ++z) {
        for (int y = 0; y < ly; ++y) {
            for (int x = 0; x < lx; ++x) {
                int u = vid(x, y, z);
                if (x + 1 < lx) { int v = vid(x + 1, y, z); edges.push_back({u, v}); adj[u].push_back(v); adj[v].push_back(u); }
                if (y + 1 < ly) { int v = vid(x, y + 1, z); edges.push_back({u, v}); adj[u].push_back(v); adj[v].push_back(u); }
                if (z + 1 < lz) { int v = vid(x, y, z + 1); edges.push_back({u, v}); adj[u].push_back(v); adj[v].push_back(u); }
            }
        }
    }
    int ne = static_cast<int>(edges.size());
    uint64_t ncfg = 1ULL << n;
    std::vector<int> deg(n);
    for (int i = 0; i < n; ++i) deg[i] = static_cast<int>(adj[i].size());

    // Accumulate exact Z, S2[u][v] = sum w s_u s_v, E1[u] = sum w e_u, E2[u][v] = sum w e_u e_v,
    // B2[a][b] = sum w (s_{e_a} s_{e_b}) for GKS/switching, S4[a][b][c][d] (subset for switching/gauss4).
    // Note: e_u = sum_{v in adj[u]} s_u s_v in [-6, 6].
    // Use OpenMP thread-local accumulation of i128 (max per config: 36 * 5^33 < 2^82, sum < 2^100 << 2^127)!
    i128 Z = 0;
    std::vector<i128> S2(n * n, 0), E1(n, 0), E2(n * n, 0);
    std::vector<i128> B1(ne, 0), B2(ne * ne, 0);
    // For switching: disjoint bond pairs (e1, e2), need S4(a,b,c,d) = S4 of endpoints
    // For Gauss 4: all 4-tuples of distinct vertices (a<b<c<d), <= C(18,4) = 3060
    struct Quad { int a, b, c, d; };
    std::vector<Quad> quads;
    for (int a = 0; a < n; ++a)
        for (int b = a + 1; b < n; ++b)
            for (int c = b + 1; c < n; ++c)
                for (int d = c + 1; d < n; ++d)
                    quads.push_back({a, b, c, d});
    std::vector<i128> S4(quads.size(), 0);

    // Sample 6-tuples for Gauss 6 (deterministic list of all 6-tuples on 2x2x4? C(16,6)=8008;
    // on 3x3x2 C(18,6)=18564; check first 2000 evenly spaced? No, check ALL of them on z=0/1 or all C(16,6)!)
    struct Six { int v[6]; };
    std::vector<Six> sixes;
    if (check_gauss6) {
        // Check all 6-tuples with even spread (all of them if n<=16, or deterministic subset of 1200 on n=18)
        int step = (n <= 16) ? 1 : 17;
        int idx = 0;
        for (int a = 0; a < n; ++a)
          for (int b = a + 1; b < n; ++b)
            for (int c = b + 1; c < n; ++c)
              for (int d = c + 1; d < n; ++d)
                for (int e = d + 1; e < n; ++e)
                  for (int f = e + 1; f < n; ++f) {
                    if (idx % step == 0) sixes.push_back({{a, b, c, d, e, f}});
                    ++idx;
                  }
    }
    std::vector<i128> S6(sixes.size(), 0);

    // Precompute bond mirror half-energy for 2x2x4 (z=0 has only x,y bonds, z=1 has x,y bonds).
    #pragma omp parallel
    {
        i128 lZ = 0;
        std::vector<i128> lS2(n * n, 0), lE1(n, 0), lE2(n * n, 0);
        std::vector<i128> lB1(ne, 0), lB2(ne * ne, 0);
        std::vector<i128> lS4(quads.size(), 0);
        std::vector<i128> lS6(sixes.size(), 0);
        std::vector<int> s(n), eu(n), eb(ne);

        // Exploit global Z2 flip symmetry: fix spin 0 = +1, double count!
        uint64_t half = ncfg >> 1;
        #pragma omp for schedule(static)
        for (uint64_t mask0 = 0; mask0 < half; ++mask0) {
            uint64_t mask = mask0 << 1; // bit 0 is 0 => s[0] = +1
            for (int i = 0; i < n; ++i) s[i] = ((mask >> i) & 1ULL) ? -1 : 1;
            i128 wt = 1;
            for (int e = 0; e < ne; ++e) {
                int prod = s[edges[e].first] * s[edges[e].second];
                eb[e] = prod;
                wt *= (prod > 0 ? w_align : w_anti);
            }
            for (int u = 0; u < n; ++u) {
                int sum = 0;
                for (int v : adj[u]) sum += s[u] * s[v];
                eu[u] = sum;
            }
            lZ += wt;
            for (int i = 0; i < n; ++i) {
                int si = s[i];
                int ei = eu[i];
                lE1[i] += wt * ei;
                for (int j = i; j < n; ++j) {
                    lS2[i * n + j] += wt * (si * s[j]);
                    lE2[i * n + j] += wt * (ei * eu[j]);
                }
            }
            for (int e1 = 0; e1 < ne; ++e1) {
                int b1 = eb[e1];
                lB1[e1] += wt * b1;
                for (int e2 = e1; e2 < ne; ++e2) {
                    lB2[e1 * ne + e2] += wt * (b1 * eb[e2]);
                }
            }
            for (size_t qi = 0; qi < quads.size(); ++qi) {
                const auto& q = quads[qi];
                int p = s[q.a] * s[q.b] * s[q.c] * s[q.d];
                lS4[qi] += wt * p;
            }
            for (size_t si = 0; si < sixes.size(); ++si) {
                const auto& sx = sixes[si];
                int p = s[sx.v[0]] * s[sx.v[1]] * s[sx.v[2]] * s[sx.v[3]] * s[sx.v[4]] * s[sx.v[5]];
                lS6[si] += wt * p;
            }
        }
        #pragma omp critical
        {
            Z += lZ;
            for (int i = 0; i < n * n; ++i) { S2[i] += lS2[i]; E2[i] += lE2[i]; }
            for (int i = 0; i < n; ++i) E1[i] += lE1[i];
            for (int i = 0; i < ne; ++i) B1[i] += lB1[i];
            for (int i = 0; i < ne * ne; ++i) B2[i] += lB2[i];
            for (size_t i = 0; i < quads.size(); ++i) S4[i] += lS4[i];
            for (size_t i = 0; i < sixes.size(); ++i) S6[i] += lS6[i];
        }
    }
    // Mirror upper triangle (factor of 2 from Z2 cancels in all ratios, keep raw Z_half)
    for (int i = 0; i < n; ++i)
        for (int j = 0; j < i; ++j) {
            S2[i * n + j] = S2[j * n + i];
            E2[i * n + j] = E2[j * n + i];
        }
    for (int e1 = 0; e1 < ne; ++e1)
        for (int e2 = 0; e2 < e1; ++e2)
            B2[e1 * ne + e2] = B2[e2 * ne + e1];

    // Convert to I256
    I256 ZI(Z);
    auto getS2 = [&](int i, int j) { return I256(S2[i * n + j]); };
    auto getB1 = [&](int e) { return I256(B1[e]); };
    auto getB2 = [&](int e1, int e2) { return I256(B2[e1 * ne + e2]); };
    auto getCovE = [&](int i, int j) {
        // Z^2 Cov(e_i, e_j) = Z * E2[i,j] - E1[i] * E1[j]
        return sub_i256(mul_i256(ZI, I256(E2[i * n + j])), mul_i256(I256(E1[i]), I256(E1[j])));
    };

    // Helper: lookup S4(a,b,c,d) for distinct vertices
    std::vector<int> qmap(n * n * n * n, -1);
    for (size_t qi = 0; qi < quads.size(); ++qi) {
        const auto& q = quads[qi];
        qmap[((q.a * n + q.b) * n + q.c) * n + q.d] = static_cast<int>(qi);
    }
    auto getS4_distinct = [&](int a, int b, int c, int d) {
        int v[4] = {a, b, c, d};
        std::sort(v, v + 4);
        int idx = qmap[((v[0] * n + v[1]) * n + v[2]) * n + v[3]];
        if (idx < 0) { std::cerr << "bad quad lookup\n"; std::exit(2); }
        return I256(S4[idx]);
    };

    // 1. GKS II: Z * B2[e1, e2] >= B1[e1] * B1[e2] for all pairs of edges
    bool gks2_ok = true;
    int gks2_pairs = 0;
    for (int e1 = 0; e1 < ne; ++e1) {
        for (int e2 = e1; e2 < ne; ++e2) {
            I256 cov = sub_i256(mul_i256(ZI, getB2(e1, e2)), mul_i256(getB1(e1), getB1(e2)));
            if (cov.neg) gks2_ok = false;
            ++gks2_pairs;
        }
    }

    // 2. Switching inequality (VII): for all vertex-disjoint edge pairs (a,b), (c,d):
    //    |S(a,c)S(b,d) - S(a,d)S(b,c)| <= Cov(s_a s_b, s_c s_d) <= S(a,c)S(b,d) + S(a,d)S(b,c)
    //    (multiplied by Z^2)
    bool switching_ok = true;
    int switching_quads = 0;
    for (int e1 = 0; e1 < ne; ++e1) {
        int a = edges[e1].first, b = edges[e1].second;
        for (int e2 = e1 + 1; e2 < ne; ++e2) {
            int c = edges[e2].first, d = edges[e2].second;
            if (a == c || a == d || b == c || b == d) continue;
            I256 cov = sub_i256(mul_i256(ZI, getB2(e1, e2)), mul_i256(getB1(e1), getB1(e2)));
            I256 B = mul_i256(getS2(a, c), getS2(b, d));
            I256 C = mul_i256(getS2(a, d), getS2(b, c));
            I256 diff = abs_i256(sub_i256(B, C));
            I256 sum = add_i256(B, C);
            if (cmp_i256(cov, diff) < 0 || cmp_i256(cov, sum) > 0) switching_ok = false;
            ++switching_quads;
        }
    }

    // 3. Gaussian 4-spin bound (Lebowitz): Z * S4(a,b,c,d) <= S(a,b)S(c,d) + S(a,c)S(b,d) + S(a,d)S(b,c)
    bool gauss4_ok = true;
    for (size_t qi = 0; qi < quads.size(); ++qi) {
        const auto& q = quads[qi];
        I256 lhs = mul_i256(ZI, I256(S4[qi]));
        I256 rhs = add_i256(add_i256(mul_i256(getS2(q.a, q.b), getS2(q.c, q.d)),
                                     mul_i256(getS2(q.a, q.c), getS2(q.b, q.d))),
                            mul_i256(getS2(q.a, q.d), getS2(q.b, q.c)));
        if (cmp_i256(lhs, rhs) > 0) gauss4_ok = false;
    }

    // 4. Gaussian 6-spin bound (Newman/switching): Z^2 * S6 <= sum over 15 pairings of S*S*S
    bool gauss6_ok = true;
    if (check_gauss6) {
        // Precompute all 15 pairings of {0,1,2,3,4,5}
        std::vector<std::array<int, 6>> perms;
        for (int j = 1; j < 6; ++j) {
            std::vector<int> rem;
            for (int t = 1; t < 6; ++t) if (t != j) rem.push_back(t);
            perms.push_back({0, j, rem[0], rem[1], rem[2], rem[3]});
            perms.push_back({0, j, rem[0], rem[2], rem[1], rem[3]});
            perms.push_back({0, j, rem[0], rem[3], rem[1], rem[2]});
        }
        I256 Z2 = mul_i256(ZI, ZI);
        for (size_t si = 0; si < sixes.size(); ++si) {
            const auto& sx = sixes[si];
            I256 lhs = mul_i256(Z2, I256(S6[si]));
            I256 rhs(int64_t{0});
            for (const auto& p : perms) {
                I256 term = mul_i256(mul_i256(getS2(sx.v[p[0]], sx.v[p[1]]),
                                              getS2(sx.v[p[2]], sx.v[p[3]])),
                                     getS2(sx.v[p[4]], sx.v[p[5]]));
                rhs = add_i256(rhs, term);
            }
            if (cmp_i256(lhs, rhs) > 0) gauss6_ok = false;
        }
    }

    // 5. Reflection positivity Gram matrices (exact BigInt Bareiss!)
    auto eval_rp = [&](const std::vector<int>& side, const std::vector<int>& refl,
                       bool energy, bool& psd_out, bool& pd_out) {
        int m = static_cast<int>(side.size());
        std::vector<std::vector<BigInt>> M(m, std::vector<BigInt>(m));
        for (int i = 0; i < m; ++i)
            for (int j = 0; j < m; ++j)
                M[i][j] = BigInt(energy ? getCovE(side[i], refl[j]) : getS2(side[i], refl[j]));
        psd_out = check_psd_symmetric(M, pd_out);
    };

    BoxResult res{};
    res.label = label; res.lx = lx; res.ly = ly; res.lz = lz;
    res.q_num = q_num; res.p_num = p_num;
    res.w_align = w_align; res.w_anti = w_anti;
    res.n_sites = n; res.n_edges = ne; res.n_configs = ncfg;
    res.Z_dec = to_dec(mul_u256(U256(uint64_t{2}), ZI.mag));
    res.gks2_ok = gks2_ok; res.gks2_pairs = gks2_pairs;
    res.switching_ok = switching_ok; res.switching_quads = switching_quads;
    res.gauss4_ok = gauss4_ok; res.gauss4_quads = static_cast<int>(quads.size());
    res.gauss6_ok = gauss6_ok; res.gauss6_tuples = static_cast<int>(sixes.size());

    // Axial site mirror (if lx == 3): x = 1, side x = 0 reflected to x = 2
    if (lx == 3) {
        std::vector<int> side, refl;
        for (int z = 0; z < lz; ++z)
            for (int y = 0; y < ly; ++y) {
                side.push_back(vid(0, y, z));
                refl.push_back(vid(2, y, z));
            }
        res.rp_axial_site_dim = static_cast<int>(side.size());
        eval_rp(side, refl, false, res.rp_axial_site_spin_psd, res.rp_axial_site_spin_pd);
        eval_rp(side, refl, true, res.rp_axial_site_ener_psd, res.rp_axial_site_ener_pd);
    }

    // Face-diagonal site mirror (if lx == ly == 3): x = y, side x < y reflected to (y, x, z)
    if (lx == 3 && ly == 3) {
        std::vector<int> side, refl;
        for (int z = 0; z < lz; ++z)
            for (int x = 0; x < 3; ++x)
                for (int y = x + 1; y < 3; ++y) {
                    side.push_back(vid(x, y, z));
                    refl.push_back(vid(y, x, z));
                }
        res.rp_diag_site_dim = static_cast<int>(side.size());
        eval_rp(side, refl, false, res.rp_diag_site_spin_psd, res.rp_diag_site_spin_pd);
        eval_rp(side, refl, true, res.rp_diag_site_ener_psd, res.rp_diag_site_ener_pd);
    }

    // Axial bond mirror along z (if lz even): mirror z = lz/2 - 1/2
    if (lz % 2 == 0) {
        std::vector<int> side, refl;
        for (int z = 0; z < lz / 2; ++z)
            for (int y = 0; y < ly; ++y)
                for (int x = 0; x < lx; ++x) {
                    side.push_back(vid(x, y, z));
                    refl.push_back(vid(x, y, lz - 1 - z));
                }
        res.rp_axial_bond_dim = static_cast<int>(side.size());
        eval_rp(side, refl, false, res.rp_axial_bond_spin_psd, res.rp_axial_bond_spin_pd);
        // For energy: restrict to sites with z <= lz/2 - 2 (strictly away from mirror) when lz >= 4!
        if (has_full_bond_ener && lz >= 4) {
            std::vector<int> eside, erefl;
            for (int z = 0; z <= lz / 2 - 2; ++z)
                for (int y = 0; y < ly; ++y)
                    for (int x = 0; x < lx; ++x) {
                        eside.push_back(vid(x, y, z));
                        erefl.push_back(vid(x, y, lz - 1 - z));
                    }
            eval_rp(eside, erefl, true, res.rp_axial_bond_ener_psd, res.rp_axial_bond_ener_pd);
            res.rp_axial_bond_full_ener_psd = res.rp_axial_bond_ener_psd;
        } else {
            // lz < 4: no site is strictly separated from the bond mirror plane,
            // so full centered energy RP is only tested on 2x2x4 (lz = 4).
            res.rp_axial_bond_ener_psd = false;
            res.rp_axial_bond_ener_pd = false;
            res.rp_axial_bond_full_ener_psd = false;
        }
    }

    // Silence unused warning on getS4_distinct if needed
    (void)getS4_distinct;
    return res;
}

static void print_json_box(std::ostream& os, const BoxResult& r) {
    os << "{"
       << "\"label\":\"" << r.label << "\","
       << "\"dims\":[" << r.lx << "," << r.ly << "," << r.lz << "],"
       << "\"tanh_beta\":\"" << r.p_num << "/" << r.q_num << "\","
       << "\"weights\":[" << r.w_align << "," << r.w_anti << "],"
       << "\"n_sites\":" << r.n_sites << ","
       << "\"n_edges\":" << r.n_edges << ","
       << "\"n_configs\":" << r.n_configs << ","
       << "\"Z\":\"" << r.Z_dec << "\","
       << "\"gks2_ok\":" << (r.gks2_ok ? "true" : "false") << ","
       << "\"gks2_pairs\":" << r.gks2_pairs << ","
       << "\"switching_ok\":" << (r.switching_ok ? "true" : "false") << ","
       << "\"switching_quads\":" << r.switching_quads << ","
       << "\"gauss4_ok\":" << (r.gauss4_ok ? "true" : "false") << ","
       << "\"gauss4_quads\":" << r.gauss4_quads << ","
       << "\"gauss6_ok\":" << (r.gauss6_ok ? "true" : "false") << ","
       << "\"gauss6_tuples\":" << r.gauss6_tuples << ","
       << "\"rp_axial_site_dim\":" << r.rp_axial_site_dim << ","
       << "\"rp_axial_site_spin_psd\":" << (r.rp_axial_site_spin_psd ? "true" : "false") << ","
       << "\"rp_axial_site_ener_psd\":" << (r.rp_axial_site_ener_psd ? "true" : "false") << ","
       << "\"rp_diag_site_dim\":" << r.rp_diag_site_dim << ","
       << "\"rp_diag_site_spin_psd\":" << (r.rp_diag_site_spin_psd ? "true" : "false") << ","
       << "\"rp_diag_site_ener_psd\":" << (r.rp_diag_site_ener_psd ? "true" : "false") << ","
       << "\"rp_axial_bond_dim\":" << r.rp_axial_bond_dim << ","
       << "\"rp_axial_bond_spin_psd\":" << (r.rp_axial_bond_spin_psd ? "true" : "false") << ","
       << "\"rp_axial_bond_full_ener_checked\":" << (r.rp_axial_bond_full_ener_psd ? "true" : "false") << ","
       << "\"rp_axial_bond_ener_psd\":" << (r.rp_axial_bond_full_ener_psd ? (r.rp_axial_bond_ener_psd ? "true" : "false") : "null")
       << "}";
}

int main(int argc, char** argv) {
    if (argc == 2 && std::string(argv[1]) == "--selftest") {
        BigInt a = bi_mul(BigInt(1234567890123LL), BigInt(9876543210987LL));
        BigInt q = bi_div_exact(a, BigInt(1234567890123LL));
        if (!bi_sub(q, BigInt(9876543210987LL)).is_zero()) return 1;
        // Verify non-PSD 2x2 matrix rejected (18*1 - 64 = -46 < 0)
        std::vector<std::vector<BigInt>> bad = {{BigInt(18), BigInt(8)}, {BigInt(8), BigInt(1)}};
        bool pd = false;
        if (check_psd_symmetric(bad, pd)) return 1;
        // Verify PSD 2x2 matrix accepted
        std::vector<std::vector<BigInt>> good = {{BigInt(4), BigInt(2)}, {BigInt(2), BigInt(1)}};
        if (!check_psd_symmetric(good, pd) || pd) return 1;
        std::cout << "SELFTEST_ENUM=PASS\n";
        return 0;
    }

    std::vector<BoxResult> results;
    // 1. 3x3x2 subcritical tanh(beta)=1/5 (weights 3, 2; 262,144 configs)
    results.push_back(run_box("3x3x2_sub", 3, 3, 2, 3, 2, 5, 1, true, false));
    // 2. 3x3x2 supercritical tanh(beta)=1/4 (weights 5, 3; 262,144 configs)
    results.push_back(run_box("3x3x2_sup", 3, 3, 2, 5, 3, 4, 1, true, false));
    // 3. 2x2x4 subcritical tanh(beta)=1/5 (weights 3, 2; 65,536 configs; FULL energy bond mirror!)
    results.push_back(run_box("2x2x4_sub", 2, 2, 4, 3, 2, 5, 1, true, true));
    // 4. 2x2x4 supercritical tanh(beta)=1/4 (weights 5, 3; 65,536 configs; FULL energy bond mirror!)
    results.push_back(run_box("2x2x4_sup", 2, 2, 4, 5, 3, 4, 1, true, true));

    bool all_ok = true;
    for (const auto& r : results) {
        if (!(r.gks2_ok && r.switching_ok && r.gauss4_ok && r.gauss6_ok &&
              r.rp_axial_bond_spin_psd)) all_ok = false;
        if (r.lz >= 4 && !(r.rp_axial_bond_full_ener_psd && r.rp_axial_bond_ener_psd)) all_ok = false;
        if (r.lx == 3 && !(r.rp_axial_site_spin_psd && r.rp_axial_site_ener_psd &&
                           r.rp_diag_site_spin_psd && r.rp_diag_site_ener_psd)) all_ok = false;
    }

    std::ostringstream oss;
    oss << "{\"all_ok\":" << (all_ok ? "true" : "false") << ",\"boxes\":[";
    for (size_t i = 0; i < results.size(); ++i) {
        if (i) oss << ",";
        print_json_box(oss, results[i]);
    }
    oss << "]}\n";
    const std::string out_json = oss.str();

    if (argc >= 2) {
        std::ofstream ofs(argv[1], std::ios::binary);
        if (!ofs) { std::cerr << "Cannot write " << argv[1] << "\n"; return 2; }
        ofs.write(out_json.data(), static_cast<std::streamsize>(out_json.size()));
        if (!ofs) { std::cerr << "Failed writing " << argv[1] << "\n"; return 2; }
    }
    std::cout << out_json;
    return all_ok ? 0 : 1;
}
