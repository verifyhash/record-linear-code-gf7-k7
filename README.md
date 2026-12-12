# New Record Linear Code over GF(7) of Dimension 7: `[91, 7, 68]_7`

[![License: MIT](https://img.shields.io/badge/License-MIT-blue.svg)](LICENSE)

Explicit $7 \times 91$ generator matrix, compact algebraic trace specification, and standalone exhaustive verifiers for a **new linear error-correcting code** over $\mathbb{F}_7 = \mathbb{Z}/7\mathbb{Z}$—**`[91, 7, 68]_7`**—strictly improving the 19-year-old lower bound in **Markus Grassl's `codetables.de`** (`67..73`, prior quasi-cyclic degree-13 code last modified `2007-02-05`, checked live `2026-12-12`) by **`+1`**. The parameter `[91, 7, 68]_7` is also absent from S. Cochinescu's recent preprint (`arXiv:2611.14433v2`, Nov 2026), whose $\mathbb{F}_7$ improvements are all of dimension $k = 8$.

The record code is constructed by extending a **pure 3-block Projective Irreducible Quasi-Twisted (PIQT)** parent base **`[87, 7, 65]_7`** (prime block length $m = 29$, included for full mathematical reproducibility; ties Axel Kohnert's `[87, 7, 65]_7` entry in `codetables.de` and is **not** claimed as a new record) with 4 projective columns chosen via exact 2-opt circular-FFT cross-correlation over $\mathbb{P}(\mathbb{F}_7^7)$.

Every claimed minimum Hamming distance $d$ and exact nonzero minimum-weight multiplicity $A_d$ (divisible by $q - 1 = 6$) is **100% exhaustively verified** directly on the explicit $7 \times n$ generator matrix across **all** $7^7 - 1 = 823,542$ nonzero codewords ($137,257$ projective codewords). This code is not claimed to be globally optimal; its distance $d = 68$ remains strictly below the upper bound $73$ listed in `codetables.de`.

## 1. New Live `codetables.de` Record Linear Code (Checked `2026-12-12`)

| Field | Parameters $[n, k]_q$ | `codetables.de` (`lo..hi`, 2026-12-12) | Prior `codetables.de` Construction | **Our Verified $d$** | Improvement | Exact Nonzero $A_d$ | Codewords Verified | Artifact |
| :---: | :---: | :---: | :--- | :---: | :---: | :---: | :---: | :--- |
| $\mathbb{F}_7$ | **`[91, 7]_7`** | `67..73` | Quasicyclic of degree 13 `[91, 7, 67]_7` (`2007-02-05`) | **`68`** | **`+1`** | `1,332` | `823,542` (all) | [`codes/gf7_n91_k7_d68.json`](codes/gf7_n91_k7_d68.json) |

- **Low-weight nonzero spectrum of `[91, 7, 68]_7`:** $A_{68} = 1,332$, $A_{69} = 4,668$, $A_{70} = 8,934$, $A_{71} = 12,234$, $A_{72} = 20,748$, $A_{73} = 31,290$.
- **Propagation check:** Standard 1-coordinate puncturing gives `[90, 7, 67]_7` (ties `codetables.de` `67..72`), 1-coordinate extension gives `[92, 7, 68]_7` (ties `codetables.de` `68..74`), and 1-coordinate shortening gives `[90, 6, 68]_7` (below `codetables.de` `69..73`). Hence **`[91, 7, 68]_7`** is the unique new record entry yielded by this matrix.

## 2. Parent Algebraic Base (Not a New Record — Included for Reproducibility)

| Field | Parameters $[n, k]_q$ | `codetables.de` (`lo..hi`, 2026-12-12) | Prior `codetables.de` Construction | **Verified $d$** | Exact Nonzero $A_d$ | Structural Properties | Artifact |
| :---: | :---: | :---: | :--- | :---: | :---: | :--- | :--- |
| $\mathbb{F}_7$ | **`[87, 7]_7`** | `65..70` | Linear `[87, 7, 65]_7` by Axel Kohnert (`2008-09-15`) | **`65`** *(tie)* | `1,392` | Pure 3-block PIQT ($m = 29$); minimal $A_{65}$ (`8` orbits = `232` projective) across all 2,366 shift pairs | [`codes/gf7_n87_k7_d65_parent.json`](codes/gf7_n87_k7_d65_parent.json) |

- **Low-weight nonzero spectrum of `[87, 7, 65]_7`:** $A_{65} = 1,392$, $A_{66} = 7,482$, $A_{67} = 9,048$, $A_{68} = 14,442$, $A_{69} = 24,012$, $A_{70} = 36,018$.

## 3. Algebraic Construction & Exact 2-Opt Circular-FFT Extension

1. **Field & Maximum-Length $\mathbb{F}_7$ LFSR Sequence:** Over $\mathbb{F}_7 = \mathbb{Z}/7\mathbb{Z}$, let $(a_t)_{t \ge 0}$ be the degree-7 linear recurrence seeded with $(0, 0, 0, 0, 0, 0, 1)$ and primitive polynomial
   $$f(X) = X^7 + 2 X^4 + 6 X^3 + 2 X^2 + 2 \in \mathbb{F}_7[X],$$
   giving the recurrence $a_{t+7} \equiv 5 a_{t+4} + a_{t+3} + 5 a_{t+2} + 5 a_t \pmod 7$ (feedback vector $c = (5, 0, 5, 1, 5, 0, 0)$). Its first projective return occurs at exactly $P = (7^7 - 1)/6 = 137,257$ with primitive scalar multiplier `5` (full period $7^7 - 1 = 823,542$).
2. **Semiprime Orbit Factorization & Minimal-$A_{65}$ PIQT Parent (`m = 29`):**
   Because $k = 7$ is prime, $\mathbb{F}_{7^7}$ has no intermediate subfields between $\mathbb{F}_7$ and $\mathbb{F}_{7^7}$, and the projective order factors into two primes: $P = 29 \cdot 4733$. Every 29-column cyclic block $\{(s + j \cdot 4733) \bmod P : 0 \le j < 29\}$ therefore has zero subfield degeneracy and exact orbit size 29. An exhaustive exact-violation FFT sweep across all $\lfloor 4733/2 \rfloor = 2,366$ non-trivial shift pairs $(0, s_1, s_2)$ identifies exactly 8 distinct non-isomorphic `[87, 7, 65]_7` 3-block PIQT codes, with the unique global minimum weight-65 multiplicity attained by shifts
   $$S = (0,\; 4612,\; 2471)$$
   having only $8$ minimum-weight orbits ($232$ projective / $1,392$ nonzero codewords at weight 65).
3. **Exact 2-Opt Circular-FFT Projective Column Extension:**
   Appending 4 pairwise projectively distinct columns from $\mathbb{P}(\mathbb{F}_7^7)$ at LFSR positions
   $$E = (130212,\; 68018,\; 24835,\; 73246)$$
   (selected via circular-FFT 1-opt followed by an exact 2-opt pair solver over all $P = 137,257$ projective columns) raises the weight of every weight-65 codeword by at least $+3$, every weight-66 codeword by at least $+2$, and every weight-67 codeword by at least $+1$, yielding **`[91, 7, 68]_7`** with exact nonzero multiplicity $A_{68} = 1,332$ ($222$ projective). Every column $c \in \{0, \dots, 90\}$ of $G_{91}$ equals the exact LFSR state window $(a_{p_c}, a_{p_c+1}, \dots, a_{p_c+6})^T$ (scalar factor $1$), all 91 columns are pairwise projectively distinct, and $\operatorname{rank}_{\mathbb{F}_7}(G_{91}) = 7$.

## 4. Independent Verification (Pure Python, C++20, SageMath, & Magma)

### Zero-Dependency Pure Python Exhaustive Verifier (`< 2s`)
```bash
sha256sum -c SHA256SUMS
python3 verify_codes_gf7.py
```
`verify_codes_gf7.py` uses **only the Python standard library** (no NumPy or external packages) to verify:
- SHA-256 digests of `codes/*.json` and `codes/*_G.txt` against `codes/index.json`;
- exact first projective LFSR return $P = 137,257$ (return multiplier `5`) and exact column-by-column equality $G[r, c] = a_{p_c + r}$;
- exact $\operatorname{rank}_{\mathbb{F}_7}(G) = 7$ and pairwise projective distinctness of all 91 columns;
- **direct zero-shortcut exhaustive $u \cdot G$ enumeration** across all $137,257$ projective ($823,542$ nonzero) codewords using an exhaustively self-tested 3-bit-sliced end-around-carry mod-7 adder, confirming exact $(d, A_d)$ and the 6-weight low spectrum;
- a mandatory negative mutation control (zeroing the last column of $G_{91}$ must drop $d < 68$).

### Standalone Zero-Shortcut C++20 Direct `u * G` Odometer Verifier
```bash
g++ -O3 -std=c++20 verify_codes_gf7.cpp -o verify_codes_gf7 && ./verify_codes_gf7
```
Directly multiplies all $137,257$ projective messages $u \in \mathbb{F}_7^7$ against `codes/*_G.txt` using 3-bit-sliced mod-7 arithmetic with zero LFSR or orbit shortcuts.

### Native SageMath & Magma Scripts
- **SageMath:** [`verify_sage.sage`](verify_sage.sage) (`sage verify_sage.sage`)
- **Magma:** [`verify_magma.m`](verify_magma.m) (`magma verify_magma.m`)

## 5. References

- M. Grassl, *Bounds on the minimum distance of linear codes and quantum codes*, `https://www.codetables.de` (checked `2026-12-12`; prior `[91, 7, 67]_7` quasi-cyclic degree-13 entry last modified `2007-02-05`; prior `[87, 7, 65]_7` entry credited to Axel Kohnert, last modified `2008-09-15`).
- S. Cochinescu, *New linear codes over $\mathrm{GF}(7)$, $\mathrm{GF}(8)$ and $\mathrm{GF}(9)$ from quasi-cyclic codes and Construction X*, `arXiv:2611.14433v2` (Nov 2026; all $\mathbb{F}_7$ improvements are of dimension $k = 8$).
- N. Aydin, I. Siap, and D. K. Ray-Chaudhuri, *The structure of 1-generator quasi-twisted codes and new linear codes*, Designs, Codes and Cryptography **24**(3), 313–326 (2001).
- VerifyHash, *Three New Record Linear Codes over GF(8) and GF(9): `[86, 8, 63]_8`, `[107, 8, 80]_8`, and `[110, 8, 84]_9`*, `doi:10.5281/zenodo.25116500` (2026).
- VerifyHash, *Five New Record Linear Codes over GF(5) of Dimension 9: `[57, 9, 36]_5` and Derived `[54, 9, 33]_5`, `[55, 9, 34]_5`, `[56, 9, 35]_5`, `[58, 9, 36]_5`*, `doi:10.5281/zenodo.25123506` (2026).
- VerifyHash, *Two New Record Linear Codes over GF(4) of Dimension 10: `[211, 10, 140]_4` and `[210, 10, 139]_4`*, `doi:10.5281/zenodo.25129895` (2026).

## Citation

If you use this generator matrix or incorporate `[91, 7, 68]_7` into code tables, please cite this release using [`CITATION.cff`](CITATION.cff).
