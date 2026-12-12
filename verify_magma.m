// Standalone Magma verification script for Release 125 (GF(7) [n, 7, d]_7 codes)
// Run: magma verify_magma.m
F := GF(7);

procedure CheckCode(fname, n, exp_d, exp_Ad)
    lines := Split(Read(fname), "\n");
    entries := [];
    for r in [1..7] do
        toks := Split(lines[r], " ");
        for c in [1..n] do
            Append(~entries, F!StringToInteger(toks[c]));
        end for;
    end for;
    G := Matrix(F, 7, n, entries);
    C := LinearCode(G);
    assert Dimension(C) eq 7;
    d := MinimumWeight(C);
    assert d eq exp_d;
    Ad := NumberOfWords(C, d);
    assert Ad eq exp_Ad;
    printf "[MAGMA PASS] [%o, 7, %o]_7 verified (A_%o = %o)!\n", n, d, d, Ad;
end procedure;

CheckCode("codes/gf7_n87_k7_d65_parent_G.txt", 87, 65, 1392);
CheckCode("codes/gf7_n91_k7_d68_G.txt",        91, 68, 1332);
quit;
