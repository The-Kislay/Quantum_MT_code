// ====================================================================
// Multi-Twisted Codes: Factorization and Field Building
// ====================================================================

function ReciprocalMonic(f)
    // Magma's built-in ReciprocalPolynomial reverses the coefficients.
    // We then make it monic by dividing by the leading coefficient.
    rec_f := ReciprocalPolynomial(f);
    return rec_f / LeadingCoefficient(rec_f);
end function;

procedure LogFieldRoot(msg, RootLogPath, PrintRoots)
    if PrintRoots then
        print msg;
    end if;
    if RootLogPath ne "" then
        PrintFile(RootLogPath, msg);
    end if;
end procedure;

function FactoriseAndBuildFields(m_list, lambda_list, q : RootLogPath := "", PrintRoots := false)
    /*
    Factorises x^{m_i} - lambda_i over GF(q) and classifies factors as
    self-reciprocal (SCR) or reciprocal pairs (CR pairs). 
    It also builds the extension fields F_f = GF(q)[x]/<f>.
    
    Returns:
      scr       : Sequence of self-reciprocal irreducible factors
      cr        : Sequence of all CR-pair factors (individual)
      cr_pairs  : Sequence of tuples <f, f_star>
      fac       : Deduplicated sequence of all factors
      eps       : AssociativeArray mapping f -> sequence of 1s and 0s
      F_scr     : AssociativeArray mapping f -> ext<Fq | f>
      F_cr      : AssociativeArray mapping f -> ext<Fq | f>
      F_cr_pair : AssociativeArray mapping <f, f_star> -> <F_f, F_fstar>
    */
    Fq := GF(q);
    P<x> := PolynomialRing(Fq);

    fac := [];
    scr := [];
    cr := [];
    cr_pairs := [];
    eps := AssociativeArray();
    seen := {}; // Using a set for fast lookup

    // Construct the polynomials x^{m_i} - lambda_i
    polys := [ x^m_list[i] - Fq!lambda_list[i] : i in [1..#m_list] ];

    // 1. Collect all unique irreducible factors
    for poly in polys do
        factors := Factorization(poly);
        for fact_tuple in factors do
            f := fact_tuple[1]; // fact_tuple is <factor, multiplicity>
            if not (f in fac) then
                Append(~fac, f);
            end if;
        end for;
    end for;

    // 2. Compute the support indicator (eps) for each factor
    for f in fac do
        eps[f] := [ (poly mod f eq 0) select 1 else 0 : poly in polys ];
    end for;

    // 3. Classify factors into SCR and CR pairs
    for f in fac do
        if f in seen then 
            continue; 
        end if;

        f_star := ReciprocalMonic(f);

        if f eq f_star then
            Append(~scr, f);
            Include(~seen, f);
        else
            Append(~cr, f);
            Include(~seen, f);
            // Check if its reciprocal is actually in our factor list
            if f_star in fac then
                Include(~seen, f_star);
                Append(~cr, f_star);
                Append(~cr_pairs, <f, f_star>); // Use Magma tuple
            end if;
        end if;
    end for;

    // 4. Build Field Extensions
    F_scr := AssociativeArray();
    F_cr := AssociativeArray();
    F_cr_pair := AssociativeArray();

    for f in scr do
        Ff := ext<Fq | f>;
        F_scr[f] := Ff;

        alpha_f := Degree(f) eq 1 select Ff!(-Coefficient(f, 0)) else Ff.1;
        LogFieldRoot(
            Sprintf("  [field-root] SCR factor f=%o, root alpha=%o in GF(%o^%o)", f, alpha_f, q, Degree(f)),
            RootLogPath,
            PrintRoots
        );
    end for;

    for pair in cr_pairs do
        f := pair[1];
        g := pair[2];
        
        Ff := ext<Fq | f>;
        Fg := ext<Fq | g>;
        alpha_f := Degree(f) eq 1 select Ff!(-Coefficient(f, 0)) else Ff.1;
        alpha_g := Degree(g) eq 1 select Fg!(-Coefficient(g, 0)) else Fg.1;
        
        F_cr[f] := Ff;
        F_cr[g] := Fg;
        F_cr_pair[pair] := <Ff, Fg>;

        LogFieldRoot(
            Sprintf("  [field-root] CR factor f=%o, root alpha=%o in GF(%o^%o)", f, alpha_f, q, Degree(f)),
            RootLogPath,
            PrintRoots
        );
        LogFieldRoot(
            Sprintf("  [field-root] CR factor f=%o, root alpha=%o in GF(%o^%o)", g, alpha_g, q, Degree(g)),
            RootLogPath,
            PrintRoots
        );
    end for;

    return scr, cr, cr_pairs, fac, eps, F_scr, F_cr_pair, F_cr;
end function;

// --- Example Usage ---
/*
q := 2;
m_list := [3, 5, 7];
lambda_list := [1, 1, 1]; // This is essentially the quasi-cyclic/GQC case

scr, cr, cr_pairs, fac, eps, F_scr, F_cr_pair, F_cr := FactoriseAndBuildFields(m_list, lambda_list, q);

print "Self-Reciprocal Factors:", scr;
print "CR Pairs:", cr_pairs;

print "\n========================================";
print " Fields (F_w) and Vector Spaces (G_w)";
print "========================================";

for f in fac do
    // Determine the type and grab the corresponding field
    if f in scr then
        type := "SCR";
        F_w := F_scr[f];
    else
        type := "CR";
        F_w := F_cr[f];
    end if;
    
    e := eps[f];
    dim_Gw := &+e; // Sum of the indicator array gives the dimension over F_w
    
    print "\nFactor g_w(x) :", f, "  [" cat type cat "]";
    print "Field F_w     :", F_w;
    print "eps indicator :", e;
    
    // Construct a string to visualize the G_w structure
    gw_str := "(";
    for i in [1..#e] do
        if e[i] eq 1 then
            gw_str *:= "F_w";
        else
            gw_str *:= "0";
        end if;
        if i lt #e then gw_str *:= ", "; end if;
    end for;
    gw_str *:= ")";
    
    print "Space G_w     :", gw_str;
    print "Dimension     :", dim_Gw, "over F_w";
    print "----------------------------------------";
end for;
*/
/*
=================== output ========================

base) dell@dell-Precision-7920-Tower:~$ magma Desktop/Kislaya/Qtm_MT_search/src/factor_field_vs.m
Magma V2.28-6     Wed May 27 2026 01:26:03 on dell-Precision-7920-Tower [Seed = 1261755323]
Type ? for help.  Type <Ctrl>-D to quit.

Loading file "Desktop/Kislaya/Qtm_MT_search/src/factor_field_vs.m"
Self-Reciprocal Factors: [
    x + 1,
    x^2 + x + 1,
    x^4 + x^3 + x^2 + x + 1
]
CR Pairs: [
    <x^3 + x + 1, x^3 + x^2 + 1>
]

========================================
 Fields (F_w) and Vector Spaces (G_w)
========================================

Factor g_w(x) : x + 1
  [SCR]
Field F_w     : Finite field of size 2
eps indicator : [ 1, 1, 1 ]
Space G_w     : (F_w, F_w, F_w)
Dimension     : 3 over F_w
----------------------------------------

Factor g_w(x) : x^2 + x + 1
  [SCR]
Field F_w     : Finite field of size 2^2
eps indicator : [ 1, 0, 0 ]
Space G_w     : (F_w, 0, 0)
Dimension     : 1 over F_w
----------------------------------------

Factor g_w(x) : x^4 + x^3 + x^2 + x + 1
  [SCR]
Field F_w     : Finite field of size 2^4
eps indicator : [ 0, 1, 0 ]
Space G_w     : (0, F_w, 0)
Dimension     : 1 over F_w
----------------------------------------

Factor g_w(x) : x^3 + x + 1
  [CR]
Field F_w     : Finite field of size 2^3
eps indicator : [ 0, 0, 1 ]
Space G_w     : (0, 0, F_w)
Dimension     : 1 over F_w
----------------------------------------

Factor g_w(x) : x^3 + x^2 + 1
  [CR]
Field F_w     : Finite field of size 2^3
eps indicator : [ 0, 0, 1 ]
Space G_w     : (0, 0, F_w)
Dimension     : 1 over F_w
----------------------------------------
> 

Total time: 0.030 seconds, Total memory usage: 32.09MB
(base) dell@dell-Precision-7920-Tower:~$ 

*/
/*
// --------------------------------------------------------------------
// Clear, labeled output for all irreducible factors of x^16 - 1 over GF(3)
// --------------------------------------------------------------------
Fq := GF(3);
P<x> := PolynomialRing(Fq);
poly := x^16 - 1;
fac := Factorization(poly);

printf "Factoring x^16 - 1 over GF(3): %o irreducible factors\n", #fac;

for idx in [1..#fac] do
    f := fac[idx][1];
    deg := Degree(f);
    f_star := ReciprocalMonic(f);
    isSCR := (f eq f_star);

    // Build extension field for this factor
    Ff := ext<Fq | f>;

    // Get generator of extension and its coefficient vector
    gen := Ff.1;
    coeffs := Eltseq(gen);
    // Reconstruct polynomial representative of the generator in a polynomial ring
    R<y> := PolynomialRing(Fq);
    rep_gen := &+[ coeffs[i]*y^(i-1) : i in [1..#coeffs] ];

    print "----------------------------------------";
    printf "Factor %o / %o\n", idx, #fac;
    printf "  Polynomial: %o\n", Sprint(f);
    printf "  Degree    : %o\n", deg;
    printf "  Reciprocal: %o\n", Sprint(f_star);
    printf "  Self-reciprocal: %o\n", isSCR;
    printf "  Field size: %o (i.e. 3^%o)\n", #Ff, deg;
    printf "  Defining polynomial for extension Ff: %o\n", Sprint(f);
    printf "  Generator (Ff.1) coefficient vector (low->high): %o\n", coeffs;
    printf "  Generator representative in %o: %o\n", "Fq[y]", Sprint(rep_gen);
    // minimal polynomial of generator is f itself; show for clarity
    printf "  Minimal polynomial (over GF(3)): %o\n", Sprint(f);
end for;
print "----------------------------------------";
*/
