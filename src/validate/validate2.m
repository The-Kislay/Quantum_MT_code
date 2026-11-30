// ====================================================================
// validate2.m — Validate QC theoretical duals and tau map
// ====================================================================
load "factor_field_vs.m";
load "constituents.m";
load "reconstruction.m";

// Setup the polynomial ring over GF(2)
Fq := GF(2);
P<x> := PolynomialRing(Fq);

// --------------------------------------------------------------------
// Core Dependencies (from main)
// --------------------------------------------------------------------
function SymplecticWeight(c, n_half)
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
    n_full := Length(C);
    n_half := n_full div 2;
    F_base := BaseRing(C);
    J := ZeroMatrix(F_base, n_full, n_full);
    for i in [1..n_half] do
        J[i, n_half+i] := 1;
        J[n_half+i, i] := -1;
    end for;
    G := BasisMatrix(C);
    M := G * J;
    return LinearCode(NullSpace(Transpose(M)));
end function;

// --------------------------------------------------------------------
// QC Code Construction
// --------------------------------------------------------------------
function BuildQCCode(n, g, f0, f1)
    /*
    Constructs a 1-generator QC code of length 2n over GF(2) from 
    the generator polynomials g(x), f0(x), and f1(x).
    */
    Rm<y> := quo< P | x^n - 1 >;
    p0 := Rm ! (g * f0);
    p1 := Rm ! (g * f1);

    rows := [];
    for i in [0..n-1] do
        shift_p0 := p0 * y^i;
        shift_p1 := p1 * y^i;
        
        // Eltseq safely returns [] for the zero polynomial
        c0 := Eltseq(shift_p0);
        c0 cat:= [ Fq!0 : j in [1 .. n - #c0] ];
        
        c1 := Eltseq(shift_p1);
        c1 cat:= [ Fq!0 : j in [1 .. n - #c1] ];
        
        Append(~rows, c0 cat c1);
    end for;

    return LinearCode(Matrix(Fq, rows));
end function;

function ApplyTauToEuclideanDual(C)
    /*
    Computes the Euclidean dual C^{\perp_E}, then applies 
    the map tau(u | v) = (v | -u) to all codewords.
    */
    C_perp_E := Dual(C);
    n_half := Length(C) div 2;
    F := BaseRing(C);
    
    tau_rows := [];
    for row in Basis(C_perp_E) do
        seq := Eltseq(row);
        u := seq[1 .. n_half];
        v := seq[n_half+1 .. 2*n_half];
        
        // tau(u | v) = (v | -u). Over GF(2), -u is just u.
        tau_row := v cat [ -val : val in u ];
        Append(~tau_rows, tau_row);
    end for;
    
    if #tau_rows eq 0 then
        return LinearCode(ZeroMatrix(F, 1, 2*n_half));
    end if;
    
    return LinearCode(Matrix(F, tau_rows));
end function;

function BuildTheoreticalSymplecticDual(n, g, f0, f1)
    /*
    Constructs the theoretical symplectic dual for a 1-generator QC code
    based on the polynomial formulas (Theorem 5).
    */
    function ReciprocalPolyFixed(p)
        coeffs := Eltseq(p);
        coeffs cat:= [ Fq!0 : i in [1 .. n - #coeffs] ];
        // bar_coeffs = [coeffs[1]] + reversed(coeffs[2..n])
        bar_coeffs := [ coeffs[1] ];
        for i in [n .. 2 by -1] do
            Append(~bar_coeffs, coeffs[i]);
        end for;
        return P ! bar_coeffs;
    end function;
    
    f0_bar := ReciprocalPolyFixed(f0);
    f1_bar := ReciprocalPolyFixed(f1);
    
    // Exact polynomial division
    h := (x^n - 1) div g;
    g_perp_e := ReciprocalPolyFixed(h);
    
    Rm<y> := quo< P | x^n - 1 >;
    f0_bar_m := Rm ! f0_bar;
    f1_bar_m := Rm ! f1_bar;
    g_perp_e_m := Rm ! g_perp_e;
    
    rows := [];
    
    // 1. Add row space of shifts of (f0_bar, f1_bar)
    for i in [0..n-1] do
        v0_poly := f0_bar_m * y^i;
        v1_poly := f1_bar_m * y^i;
        
        v0 := Eltseq(v0_poly); v0 cat:= [ Fq!0 : j in [1 .. n - #v0] ];
        v1 := Eltseq(v1_poly); v1 cat:= [ Fq!0 : j in [1 .. n - #v1] ];
        Append(~rows, v0 cat v1);
    end for;
    
    // 2. Add row space of shifts of (0, g_perp_e)
    for i in [0..n-1] do
        v0 := [ Fq!0 : j in [1..n] ];
        v1_poly := g_perp_e_m * y^i;
        v1 := Eltseq(v1_poly); v1 cat:= [ Fq!0 : j in [1 .. n - #v1] ];
        Append(~rows, v0 cat v1);
    end for;
    
    return LinearCode(Matrix(Fq, rows));
end function;

// --------------------------------------------------------------------
// Validation Examples
// --------------------------------------------------------------------

procedure RunExample2()
    print "============================================================";
    print "Verifying Example 2";
    print "============================================================";
    n := 21;
    g := x^6 + x^5 + x^4 + x^2 + 1;
    f0 := x^11 + x^6 + x^5 + x^2 + x + 1;
    f1 := x^12 + x^7 + x^6 + x^5 + x^2 + x + 1;

    C := BuildQCCode(n, g, f0, f1);
    dim := Dimension(C);
    length := Length(C);
    
    printf "Constructed Code C parameters: [%o, %o]\n", length, dim;
    if length eq 42 and dim eq 15 then
        print "  -> Matched: C is an [42, 15] code.";
    else
        print "  -> Mismatch in C parameters.";
    end if;

    print "Computing exact symplectic distance of C...";
    ds := MinSymplecticDist(C, n);
    printf "Symplectic distance d_s(C) = %o\n", ds;
    
    if ds eq 8 then
        print "  -> Matched: Symplectic distance of C is 8.";
    else
        print "  -> Mismatch in distance.";
    end if;
        
    print "Verifying tau(C^perp_E) == C^perp_S...";
    C_perp_s := SymplecticDual(C);
    tau_C_perp_E := ApplyTauToEuclideanDual(C);
    
    if C_perp_s eq tau_C_perp_E then
        print "  -> Matched: Computed C^perp_S is indeed exactly tau(C^perp_E).";
    else
        print "  -> Mismatch in tau(C^perp_E) verification.";
    end if;
    print "";
end procedure;

procedure RunExample4()
    print "============================================================";
    print "Verifying Example 4";
    print "============================================================";
    n := 15;
    g := x^4 + x + 1;
    f0 := x^13 + x^12 + x^11 + x^8 + x^7 + x^4 + x^3 + x^2 + 1;
    f1 := x^13 + x^9 + x^8 + x^7 + x^6 + x^2 + 1;

    C := BuildQCCode(n, g, f0, f1);
    dim := Dimension(C);
    length := Length(C);
    
    printf "Constructed Code C parameters: [%o, %o]\n", length, dim;
    if length eq 30 and dim eq 11 then
        print "  -> Matched: C is an [30, 11] code.";
    else
        print "  -> Mismatch in C parameters.";
    end if;

    print "Computing symplectic dual C_perp_s...";
    C_perp_s := SymplecticDual(C);
    
    print "Verifying tau(C^perp_E) == C^perp_S...";
    tau_C_perp_E := ApplyTauToEuclideanDual(C);
    if C_perp_s eq tau_C_perp_E then
        print "  -> Matched: Computed C^perp_S is indeed exactly tau(C^perp_E).";
    else
        print "  -> Mismatch in tau(C^perp_E) verification.";
    end if;

    print "Verifying computed dual against theoretical polynomial formula (Theorem 5)...";
    theoretical_dual := BuildTheoreticalSymplecticDual(n, g, f0, f1);
    if C_perp_s eq theoretical_dual then
        print "  -> Matched: Computed C^perp_S perfectly matches the theoretical dual construction.";
    else
        print "  -> Mismatch: Computed dual differs from theoretical construction.";
    end if;

    dim_perp := Dimension(C_perp_s);
    printf "Constructed Dual C_perp_s parameters: [%o, %o]\n", length, dim_perp;
    if dim_perp eq 19 then
         print "  -> Matched: Symplectic dual is a [30, 19] code.";
    end if;
         
    print "Computing exact symplectic distance of C_perp_s...";
    d_perp := MinSymplecticDist(C_perp_s, n);
    printf "Symplectic distance d_s(C_perp_s) = %o\n", d_perp;
    
    if d_perp eq 4 then
        print "  -> Matched: Symplectic dual distance is 4.";
        print "  -> Matched: Yields a [[15, 4, 4]]_2 QECC.";
    else
        print "  -> Mismatch in dual distance.";
    end if;
    print "";
end procedure;

// ====================================================================
// Execution
// ====================================================================

RunExample2();
RunExample4();
print "All validations completed.";