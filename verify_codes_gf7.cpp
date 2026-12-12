// Standalone zero-dependency C++20 exhaustive direct u*G odometer verifier for Release 125:
// Verifies [87, 7, 65]_7 (parent base) and [91, 7, 68]_7 (NEW LIVE codetables.de RECORD)
// by directly multiplying ALL 137,257 projective (= 823,542 nonzero) messages u in GF(7)^7
// against the explicit generator matrices loaded from codes/*_G.txt (zero LFSR shortcuts!).
// Compile & run: g++ -O3 -std=c++20 verify_codes_gf7.cpp -o verify_codes_gf7 && ./verify_codes_gf7
#include <array>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>

struct Target {
    const char* path;
    int n;
    int expected_d;
    uint64_t expected_Ad_nonzero;
};

struct Vec7 {
    // 3-bit-sliced representation of up to 128 GF(7) entries across 2 uint64_t words
    uint64_t b0[2]{0, 0};
    uint64_t b1[2]{0, 0};
    uint64_t b2[2]{0, 0};
};

static inline Vec7 add_mod7(const Vec7& a, const Vec7& b) {
    Vec7 out;
    for (int w = 0; w < 2; ++w) {
        uint64_t s0 = a.b0[w] ^ b.b0[w], c0 = a.b0[w] & b.b0[w];
        uint64_t t1 = a.b1[w] ^ b.b1[w], s1 = t1 ^ c0, c1 = (a.b1[w] & b.b1[w]) | (t1 & c0);
        uint64_t t2 = a.b2[w] ^ b.b2[w], s2 = t2 ^ c1, c2 = (a.b2[w] & b.b2[w]) | (t2 & c1);
        uint64_t r0 = s0 ^ c2, d0 = s0 & c2;
        uint64_t r1 = s1 ^ d0, d1 = s1 & d0;
        uint64_t r2 = s2 ^ d1;
        uint64_t is7 = r0 & r1 & r2;
        out.b0[w] = r0 ^ is7;
        out.b1[w] = r1 ^ is7;
        out.b2[w] = r2 ^ is7;
    }
    return out;
}

static inline int weight_vec7(const Vec7& v) {
    return __builtin_popcountll(v.b0[0] | v.b1[0] | v.b2[0])
         + __builtin_popcountll(v.b0[1] | v.b1[1] | v.b2[1]);
}

static std::vector<std::vector<uint8_t>> load_G(const char* path, int k, int n) {
    std::ifstream in(path);
    if (!in) throw std::runtime_error(std::string("Failed to open ") + path);
    std::vector<std::vector<uint8_t>> G(k, std::vector<uint8_t>(n, 0));
    std::string line;
    for (int r = 0; r < k; ++r) {
        if (!std::getline(in, line)) throw std::runtime_error("Unexpected EOF");
        std::istringstream iss(line);
        for (int c = 0; c < n; ++c) {
            int val = -1;
            if (!(iss >> val) || val < 0 || val > 6) throw std::runtime_error("Invalid GF(7) entry");
            G[r][c] = static_cast<uint8_t>(val);
        }
    }
    return G;
}

static void verify_one(const Target& T) {
    constexpr int K = 7;
    auto G = load_G(T.path, K, T.n);

    std::array<std::array<Vec7, 7>, K> scaled{};
    for (int r = 0; r < K; ++r) {
        for (int a = 0; a < 7; ++a) {
            Vec7 v{};
            for (int c = 0; c < T.n; ++c) {
                uint8_t prod = static_cast<uint8_t>((a * G[r][c]) % 7);
                int w = c >> 6, bit = c & 63;
                if (prod & 1) v.b0[w] |= (1ULL << bit);
                if (prod & 2) v.b1[w] |= (1ULL << bit);
                if (prod & 4) v.b2[w] |= (1ULL << bit);
            }
            scaled[r][a] = v;
        }
    }

    int min_d = T.n + 1;
    uint64_t min_proj = 0;
    uint64_t checked_proj = 0;

    auto dfs = [&](auto&& self, int r, const Vec7& acc) -> void {
        if (r == K) {
            int wt = weight_vec7(acc);
            if (wt < min_d) { min_d = wt; min_proj = 1; }
            else if (wt == min_d) { ++min_proj; }
            ++checked_proj;
            return;
        }
        self(self, r + 1, acc);
        for (int a = 1; a < 7; ++a) {
            self(self, r + 1, add_mod7(acc, scaled[r][a]));
        }
    };

    for (int lead = 0; lead < K; ++lead) {
        dfs(dfs, lead + 1, scaled[lead][1]);
    }

    if (checked_proj != 137257ULL) throw std::runtime_error("Projective count mismatch");
    uint64_t Ad_nz = min_proj * 6ULL;
    std::cout << "[C++20 EXHAUSTIVE DIRECT u*G] [" << T.n << ", 7, " << min_d << "]_7: "
              << "checked " << (checked_proj * 6ULL) << " nonzero codewords, "
              << "A_" << min_d << " = " << Ad_nz << "\n";
    if (min_d != T.expected_d || Ad_nz != T.expected_Ad_nonzero) {
        throw std::runtime_error("Mismatch vs claimed (d, A_d)!");
    }
}

int main() {
    const Target targets[] = {
        {"codes/gf7_n87_k7_d65_parent_G.txt", 87, 65, 1392ULL},
        {"codes/gf7_n91_k7_d68_G.txt",        91, 68, 1332ULL},
    };
    for (const auto& t : targets) verify_one(t);
    std::cout << "[VERIFY PASS] Both GF(7) [n, 7, d]_7 codes independently verified over all 823,542 nonzero codewords.\n";
    return 0;
}
