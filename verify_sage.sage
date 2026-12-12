# Standalone SageMath verification script for Release 125 (GF(7) [n, 7, d]_7 codes)
# Run: sage verify_sage.sage
import json
F = GF(7)

for slug, exp_n, exp_d in [
    ("gf7_n87_k7_d65_parent", 87, 65),
    ("gf7_n91_k7_d68", 91, 68),
]:
    data = json.load(open(f"codes/{slug}.json"))
    G = matrix(F, [[F(v) for v in row] for row in data["G"]])
    C = LinearCode(G)
    assert C.length() == exp_n and C.dimension() == 7
    d = C.minimum_distance()
    assert d == exp_d, f"{slug}: expected d={exp_d}, got {d}"
    print(f"[SAGE PASS] [{exp_n}, 7, {d}]_7 verified!")
