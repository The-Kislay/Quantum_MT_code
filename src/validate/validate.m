// ====================================================================
// Validate MT/QC Codes against known EAQECC bounds
// ====================================================================

// (Assuming factor_field_vs.m and reconstruction.m are loaded)

// --------------------------------------------------------------------
// Core MT / Symplectic Utilities
// --------------------------------------------------------------------
load "factor_field_vs.m";
load "constituents.m";
load "reconstruction.m";

function SymplecticWeight(c, n_half)
    // Computes swt(a|b) as defined in Eq II.1
    seq := Eltseq(c);
    w := 0;
    for i in [1..n_half] do
        if seq[i] ne 0 or seq[n_half + i] ne 0 then
            w +:= 1;
        end if;
    end for;
    return w;
end function;

function MinSymplecticDist(C, n_half)
    // Brute force over C; feasible in Magma for dim <= 25
    best := Infinity();
    for c in C do
        if not IsZero(c) then
            w := SymplecticWeight(c, n_half);
            if w lt best then
                best := w;
            end if;
        end if;
    end for;
    return best;
end function;

function SymplecticDual(C)
    Fq := BaseRing(C);
    n_full := Length(C);
    n_half := n_full div 2;
    
    J := ZeroMatrix(Fq, n_full, n_full);
    for i in [1..n_half] do
        J[i, n_half+i] := 1;
        J[n_half+i, i] := -1;
    end for;
    
    G := BasisMatrix(C);
    M := G * J;
    
    // Nullspace of Transpose gets the right kernel
    K := NullSpace(Transpose(M)); 
    return LinearCode(K);
end function;

function ComputeQuantumParams(C, C_perp)
    // Computes [[n+e, n-k+e]] quantum parameters from Theorem III.4
    n_full := Length(C);
    n_half := n_full div 2;
    k := Dimension(C);
    
    C_int := C meet C_perp;
    dim_int := Dimension(C_int);
    
    e := (k - dim_int) div 2;
    nq := n_half + e;
    kq := n_half - k + e;
    
    return nq, kq;
end function;

function MakeQCCode(n_block, g, f0, f1, q)
    Fq := GF(q);
    P<x> := PolynomialRing(Fq);
    Rm<y> := quo< P | x^n_block - 1 >;
    
    gf0 := Rm ! (g * f0);
    gf1 := Rm ! (g * f1);
    k := n_block - Degree(g);
    
    rows := [];
    for i in [0..k-1] do
        yi_gf0 := y^i * gf0;
        yi_gf1 := y^i * gf1;
        
        c0 := Eltseq(yi_gf0);
        c0 cat:= [ Fq!0 : j in [1 .. n_block - #c0] ];
        
        c1 := Eltseq(yi_gf1);
        c1 cat:= [ Fq!0 : j in [1 .. n_block - #c1] ];
        
        Append(~rows, c0 cat c1);
    end for;
    
    return LinearCode(Matrix(Fq, rows)), k;
end function;

// --------------------------------------------------------------------
// Pipeline Test Utilities
// --------------------------------------------------------------------

function BuildAllSOConstituents(scr, cr_pairs, eps, F_scr, F_cr, Q, M_LIST, LAMBDA_LIST)
    // Same as MakeConstituents but forces every SCR to be strictly self-orthogonal
    Fq := GF(Q);
    ell := #M_LIST;
    tot := 2 * ell;
    
    _, weights_int := ComputeWeights(M_LIST, LAMBDA_LIST, Q);
    
    C_w := AssociativeArray();
    
    for f in scr do
        Ff := F_scr[f];
        actL1 := [ i : i in [1..ell] | eps[f][i] eq 1 ];
        actL2 := [ ell + i : i in [1..ell] | eps[f][ell+i] eq 1 ];
        k := #actL1;
        
        V_2k := VectorSpace(Ff, 2 * k);
        w_active := [ weights_int[i] : i in actL1 ];
        use_sigma := Degree(f) gt 1;
        
        subsp := RandomWeightedSelfSymplecticSubspace(V_2k, w_active, use_sigma);
        basis := [];
        for v in Basis(subsp) do
            vl := Eltseq(v);
            ext_v := [ Ff!0 : _ in [1..tot] ];
            for j in [1..k] do
                ext_v[actL1[j]] := vl[j];
                ext_v[actL2[j]] := vl[k + j];
            end for;
            Append(~basis, ext_v);
        end for;
        
        if #basis eq 0 then basis := [ [ Ff!0 : _ in [1..tot] ] ]; end if;
        C_w[f] := basis;
    end for;
    
    // (CR pairs omitted here for brevity, you can copy the CR loop from constituents.m)
    
    return C_w;
end function;

function MTShift(c, full_m, full_l)
    seq := Eltseq(c);
    Fq := Universe(seq);
    out := [];
    idx := 1;
    
    for b in [1..#full_m] do
        lam := Fq ! full_l[b];
        m := full_m[b];
        block := seq[idx .. idx+m-1];
        
        // Cyclically shift right and multiply wrapped element by lambda
        shifted_block := [ lam * block[m] ] cat block[1 .. m-1];
        out cat:= shifted_block;
        idx +:= m;
    end for;
    
    return VectorSpace(Fq, #seq) ! out;
end function;

// --------------------------------------------------------------------
// Validation Routine
// --------------------------------------------------------------------

procedure Validate(label, n_block, g, f0, f1, q, exp_k, exp_k_dual, exp_nq, exp_kq, exp_ds_dual, compute_ds)
    n_full := 2 * n_block;
    printf "\n--------------------------------------------------------------\n";
    printf "  %o\n", label;
    printf "--------------------------------------------------------------\n";
    
    C, k_theory := MakeQCCode(n_block, g, f0, f1, q);
    k := Dimension(C);
    passed := true;
    
    procedure chk(ok, msg_ok, msg_fail)
        if ok then
            printf "  ✓  %o\n", msg_ok;
        else
            printf "  ✗  %o\n", msg_fail;
            passed := false;
        end if;
    end procedure;
    
    chk(Length(C) eq n_full, 
        Sprintf("Length  = %o   (expected %o)", Length(C), n_full), 
        Sprintf("Length MISMATCH  got %o, expected %o", Length(C), n_full));
        
    chk(k eq exp_k, 
        Sprintf("dim(C)  = %o   (expected %o)", k, exp_k), 
        Sprintf("dim(C) MISMATCH  got %o, expected %o", k, exp_k));
        
    C_perp := SymplecticDual(C);
    k_perp := Dimension(C_perp);
    
    chk(k_perp eq exp_k_dual, 
        Sprintf("dim(C^⊥S) = %o   (expected %o)", k_perp, exp_k_dual), 
        Sprintf("dim(C^⊥S) MISMATCH  got %o, expected %o", k_perp, exp_k_dual));
        
    self_orth := C subset C_perp;
    chk(self_orth, 
        "C ⊆ C^⊥S  (symplectically self-orthogonal)", 
        "C ⊄ C^⊥S  — NOT symplectically self-orthogonal!");
        
    nq, kq := ComputeQuantumParams(C, C_perp);
    
    chk(nq eq exp_nq, 
        Sprintf("Quantum n_q = %o   (expected %o)", nq, exp_nq), 
        Sprintf("Quantum n_q MISMATCH  got %o, expected %o", nq, exp_nq));
        
    chk(kq eq exp_kq, 
        Sprintf("Quantum k_q = %o   (expected %o)", kq, exp_kq), 
        Sprintf("Quantum k_q MISMATCH  got %o, expected %o", kq, exp_kq));
        
    if compute_ds then
        printf "  ·  Computing ds(C^⊥S) by brute force (dim=%o)...\n", k_perp;
        ds := MinSymplecticDist(C_perp, n_block);
        chk(ds eq exp_ds_dual, 
            Sprintf("ds(C^⊥S) = %o   (expected %o)", ds, exp_ds_dual), 
            Sprintf("ds(C^⊥S) MISMATCH  got %o, expected %o", ds, exp_ds_dual));
    end if;
    
    if passed then
        printf "\n  >> PASSED ✓\n";
    else
        printf "\n  >> FAILED ✗\n";
    end if;
end procedure;

// ====================================================================
// Execution
// ====================================================================

Fq := GF(2);
P<x> := PolynomialRing(Fq);

print "==============================================================";
print "  Validation against Guan et al. arXiv:2212.14225v5";
print "==============================================================";

// Example 4
g4 := x^4 + x + 1;
f04 := x^13 + x^12 + x^11 + x^8 + x^7 + x^4 + x^3 + x^2 + 1;
f14 := x^13 + x^9 + x^8 + x^7 + x^6 + x^2 + 1;

Validate("Example 4 (Section IV): n=15 -> [[15, 4, 4]]_2", 15, g4, f04, f14, 2, 
         11, 19, 15, 4, 4, true);

// Example 1
g1 := x^5 + x^4 + x + 1;
f01 := x^34 + x^33 + x^32 + x^30 + x^29 + x^28 + x^26 + x^24 + x^23 + x^22 + x^19 + x^16 + x^15 + x^14 + x^12 + x^10 + x^9 + x^8 + x^6 + x^5 + x^4;
f11 := x^37 + x^35 + x^34 + x^30 + x^29 + x^23 + x^20 + x^18 + x^15 + x^9 + x^8 + x^4 + x^3 + x;

Validate("Example 1 (Section III): n=40 -> [[40, 5, 10]]_2", 40, g1, f01, f11, 2, 
         35, 45, 40, 5, 10, false);