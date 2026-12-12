#!/usr/bin/env python3
"""
Standalone zero-dependency pure-Python exhaustive verifier for Release 125:
  - [91, 7, 68]_7 (NEW LIVE codetables.de RECORD: 67 -> 68, exact A_68 = 1,332)
  - [87, 7, 65]_7 (Parent prime-m=29 3-block PIQT base: ties codetables.de 65, exact A_65 = 1,392)

Uses ONLY the Python standard library (zero numpy/third-party packages) and verifies:
  1. SHA-256 digests of codes/*.json and codes/*_G.txt against codes/index.json.
  2. Exact GF(7) primitive LFSR projective period P = 137,257 = 29 * 4,733 (with return multiplier 5).
  3. Exact column-by-column equality G[r][c] == seq[pos_c + r] (scalar factor = 1) between algebraic spec,
     JSON matrix, and whitespace-separated *_G.txt file.
  4. Exact rank k = 7 over GF(7) and pairwise projective distinctness of all 91 columns.
  5. Direct ZERO-SHORTCUT exhaustive enumeration of ALL 137,257 projective (= 823,542 nonzero) messages
     u in GF(7)^7 against the explicit generator matrix G using an exact 3-bit-sliced end-around-carry
     mod-7 adder (verified exhaustively on all 7 x 7 = 49 input pairs).
  6. Mandatory negative mutation control (corrupting a single entry of G_91 must fail the claimed minimum distance).
"""
import hashlib
import json
import pathlib
import sys
import time

ROOT = pathlib.Path(__file__).resolve().parent
Q = 7
K = 7
M = 29
P = (Q**K - 1) // (Q - 1)  # 137,257
N_ORB = P // M              # 4,733
FEEDBACK = [5, 0, 5, 1, 5, 0, 0]
EXPECTED_MULT = 5


def sha256_file(p: pathlib.Path) -> str:
    return hashlib.sha256(p.read_bytes()).hexdigest()


def load_g_txt(p: pathlib.Path, k: int, n: int):
    lines = [ln.strip() for ln in p.read_text().splitlines() if ln.strip()]
    assert len(lines) == k, f"{p}: expected {k} rows, got {len(lines)}"
    G = []
    for ln in lines:
        row = [int(x) for x in ln.split()]
        assert len(row) == n, f"{p}: expected {n} cols, got {len(row)}"
        assert all(0 <= x < Q for x in row), f"{p}: invalid GF(7) entry"
        G.append(row)
    return G


def gf7_rank(G):
    R = [row[:] for row in G]
    rows, cols = len(R), len(R[0])
    r = 0
    for c in range(cols):
        piv = next((i for i in range(r, rows) if R[i][c] != 0), None)
        if piv is None:
            continue
        R[r], R[piv] = R[piv], R[r]
        inv = pow(R[r][c], Q - 2, Q)
        R[r] = [(x * inv) % Q for x in R[r]]
        for i in range(rows):
            if i != r and R[i][c] != 0:
                f = R[i][c]
                R[i] = [(R[i][j] - f * R[r][j]) % Q for j in range(cols)]
        r += 1
        if r == rows:
            break
    return r


def check_projectively_distinct(G):
    rows, cols = len(G), len(G[0])
    seen = set()
    for c in range(cols):
        col = [G[r][c] for r in range(rows)]
        nz = next((x for x in col if x != 0), 0)
        if nz == 0:
            return False
        inv = pow(nz, Q - 2, Q)
        norm = tuple((x * inv) % Q for x in col)
        if norm in seen:
            return False
        seen.add(norm)
    return True


def verify_bitsliced_mod7_adder():
    """Exhaustively prove the 3-bit end-around-carry mod-7 adder on all 49 pairs (a, b) in GF(7)^2."""
    for a in range(7):
        a0, a1, a2 = a & 1, (a >> 1) & 1, (a >> 2) & 1
        for b in range(7):
            b0, b1, b2 = b & 1, (b >> 1) & 1, (b >> 2) & 1
            s0 = a0 ^ b0; c0 = a0 & b0
            t1 = a1 ^ b1; s1 = t1 ^ c0; c1 = (a1 & b1) | (t1 & c0)
            t2 = a2 ^ b2; s2 = t2 ^ c1; c2 = (a2 & b2) | (t2 & c1)
            r0 = s0 ^ c2; d0 = s0 & c2
            r1 = s1 ^ d0; d1 = s1 & d0
            r2 = s2 ^ d1
            is7 = r0 & r1 & r2
            r0 ^= is7; r1 ^= is7; r2 ^= is7
            got = r0 | (r1 << 1) | (r2 << 2)
            assert got == (a + b) % 7, f"Adder mismatch {a}+{b}: {got}"


def pack_row(row):
    b0 = b1 = b2 = 0
    for c, v in enumerate(row):
        if v & 1:
            b0 |= 1 << c
        if v & 2:
            b1 |= 1 << c
        if v & 4:
            b2 |= 1 << c
    return b0, b1, b2


def exhaustive_direct_uG_gf7(G):
    """
    Zero-shortcut direct u * G enumeration across ALL 137,257 projective (= 823,542 nonzero)
    messages u in GF(7)^7 using 3-bit-sliced Python int arithmetic over all n columns in parallel.
    """
    rows, cols = len(G), len(G[0])
    assert rows == K
    # Precompute packed scalar multiples a * row_r (mod 7) for a in 0..6
    scaled = []
    for r in range(rows):
        row_mults = []
        for a in range(Q):
            row_mults.append(pack_row([(a * x) % Q for x in G[r]]))
        scaled.append(row_mults)

    hist = [0] * (cols + 1)
    checked = [0]

    def dfs(r, a0, a1, a2):
        if r == rows - 1:
            # Innermost loop unrolled over a in 0..6 (a=0 is current accumulator)
            hist[(a0 | a1 | a2).bit_count()] += 1
            m_last = scaled[r]
            for a in (1, 2, 3, 4, 5, 6):
                b0, b1, b2 = m_last[a]
                s0 = a0 ^ b0; c0 = a0 & b0
                t1 = a1 ^ b1; s1 = t1 ^ c0; c1 = (a1 & b1) | (t1 & c0)
                t2 = a2 ^ b2; s2 = t2 ^ c1; c2 = (a2 & b2) | (t2 & c1)
                r0 = s0 ^ c2; d0 = s0 & c2
                r1 = s1 ^ d0; d1 = s1 & d0
                r2 = s2 ^ d1
                is7 = r0 & r1 & r2
                hist[((r0 ^ is7) | (r1 ^ is7) | (r2 ^ is7)).bit_count()] += 1
            checked[0] += 7
            return
        # a = 0 branch
        dfs(r + 1, a0, a1, a2)
        mr = scaled[r]
        for a in (1, 2, 3, 4, 5, 6):
            b0, b1, b2 = mr[a]
            s0 = a0 ^ b0; c0 = a0 & b0
            t1 = a1 ^ b1; s1 = t1 ^ c0; c1 = (a1 & b1) | (t1 & c0)
            t2 = a2 ^ b2; s2 = t2 ^ c1; c2 = (a2 & b2) | (t2 & c1)
            r0 = s0 ^ c2; d0 = s0 & c2
            r1 = s1 ^ d0; d1 = s1 & d0
            r2 = s2 ^ d1
            is7 = r0 & r1 & r2
            dfs(r + 1, r0 ^ is7, r1 ^ is7, r2 ^ is7)

    # Leading nonzero coordinate == 1 covers all (7^7 - 1)/6 = 137,257 projective messages!
    for lead in range(rows):
        b0, b1, b2 = scaled[lead][1]
        if lead == rows - 1:
            hist[(b0 | b1 | b2).bit_count()] += 1
            checked[0] += 1
        else:
            dfs(lead + 1, b0, b1, b2)

    assert checked[0] == P, f"Expected {P} projective messages, checked {checked[0]}"
    min_d = next(w for w, cnt in enumerate(hist) if cnt > 0)
    a_d_proj = hist[min_d]
    a_d_nz = a_d_proj * (Q - 1)
    low_spec = {
        str(w): hist[w] * (Q - 1)
        for w in range(min_d, min(cols + 1, min_d + 6))
        if hist[w] > 0
    }
    return min_d, a_d_nz, a_d_proj, low_spec


def main():
    t0 = time.time()
    verify_bitsliced_mod7_adder()

    # 1. Verify GF(7) LFSR period and scalar return multiplier
    st = [0] * (K - 1) + [1]
    taps = [(j, FEEDBACK[j]) for j in range(K) if FEEDBACK[j] != 0]
    seq = [0] * (P + K)
    first_ret = None
    ret_mult = None
    for t in range(P + K):
        if t > 0 and first_ret is None and all(st[r] == 0 for r in range(K - 1)) and st[K - 1] != 0:
            first_ret = t
            ret_mult = st[K - 1]
        seq[t] = st[0]
        acc = 0
        for j, cj in taps:
            sj = st[j]
            if sj:
                acc += cj * sj
        st.pop(0)
        st.append(acc % Q)
    assert first_ret == P and ret_mult == EXPECTED_MULT, f"LFSR period/mult mismatch: {first_ret}, {ret_mult}"
    print(f"[OK] LFSR projective period verified: P = {P:,} = {M} * {N_ORB}, mult = {ret_mult} (full order {6*P:,})")

    # 2. Load index and verify every code exhaustively
    idx = json.loads((ROOT / "codes" / "index.json").read_text())
    assert idx["projective_codewords_total"] == P
    assert idx["nonzero_codewords_total"] == P * (Q - 1)

    G91_ref = None
    for entry in idx["codes"]:
        jp = ROOT / entry["json_file"]
        gp = ROOT / entry["g_txt_file"]
        assert sha256_file(jp) == entry["json_sha256"], f"SHA-256 mismatch for {jp}"
        assert sha256_file(gp) == entry["g_txt_sha256"], f"SHA-256 mismatch for {gp}"

        data = json.loads(jp.read_text())
        n = entry["n"]
        G_json = data["G"]
        G_txt = load_g_txt(gp, K, n)
        assert G_json == G_txt, f"JSON vs *_G.txt mismatch for {entry['slug']}"

        # Verify exact column-by-column equality with LFSR state vectors (scalar factor = 1)
        pos_list = data["algebraic_spec"]["column_positions_mod_P"]
        assert len(pos_list) == n and len(set(pos_list)) == n
        for c, pos in enumerate(pos_list):
            p = pos % P
            for r in range(K):
                assert G_json[r][c] == seq[p + r], f"LFSR column mismatch at col={c}, row={r}"

        assert gf7_rank(G_json) == K, f"Rank != {K} for {entry['slug']}"
        assert check_projectively_distinct(G_json), f"Duplicate projective columns in {entry['slug']}"

        # Direct zero-shortcut exhaustive u*G enumeration over ALL 823,542 nonzero codewords!
        t1 = time.time()
        d, a_nz, a_proj, low_spec = exhaustive_direct_uG_gf7(G_json)
        assert d == entry["d"] == data["d"], f"d mismatch: {d} != {entry['d']}"
        assert a_nz == entry["a_d_nonzero"] == data["a_d_nonzero"], f"A_d mismatch: {a_nz} != {entry['a_d_nonzero']}"
        assert a_proj == entry["a_d_proj"] == data["a_d_proj"]
        assert low_spec == entry["low_weight_spectrum_nonzero"] == data["low_weight_spectrum_nonzero"]
        role = "NEW RECORD" if entry["is_new_record"] else "PARENT BASE (TIE)"
        print(f"[PASS] {entry['slug']} [{n}, {K}, {d}]_7 ({role}) | A_{d} = {a_nz:,} (proj={a_proj:,}) | {P*(Q-1):,} codewords in {time.time()-t1:.2f}s")
        if n == 91:
            G91_ref = G_json

    # 3. Negative mutation control: zeroing out the last column of G_91 MUST drop d below 68!
    assert G91_ref is not None
    G_mut = [row[:-1] + [0] for row in G91_ref]
    d_mut, _, _, _ = exhaustive_direct_uG_gf7(G_mut)
    assert d_mut < 68, f"Mutation control failed: expected d_mut < 68, got {d_mut}"
    print(f"[PASS] Negative mutation control: zeroing last column drops d from 68 -> {d_mut} (< 68, MUST FAIL caught!)")

    print(f"[VERIFY PASS] All {len(idx['codes'])} GF(7) codes 100% exhaustively verified across all {P*(Q-1):,} nonzero codewords in {time.time()-t0:.2f}s.")


if __name__ == "__main__":
    main()
