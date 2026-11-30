// ====================================================================
// search_math.m - Core Bounding and Exact Distance Computations
// ====================================================================

load "factor_field_vs.m";
load "constituents.m";
load "reconstruction.m";
load "bounds_table.m"; 

// --------------------------------------------------------------------
// Symplectic dual (also used by main1.m — define once, here)
// --------------------------------------------------------------------
function SymplecticDualLocal(C)
    Fq_b := BaseRing(C);
    n := Length(C);
    n2 := n div 2;
    J := ZeroMatrix(Fq_b, n, n);
    for i in [1..n2] do J[i, n2+i] := 1; J[n2+i, i] := -1; end for;
    G := BasisMatrix(C);
    if Nrows(G) eq 0 then return LinearCode(ZeroMatrix(Fq_b, 1, n)); end if;
    M := G * J;
    return LinearCode(NullSpace(Transpose(M)));
end function;

// --------------------------------------------------------------------
// Symplectic inner product on F_q^{2*n_half} with layout (X | Z)
// --------------------------------------------------------------------
function SymplecticInnerProd(u, v, n_half)
    Fq := BaseRing(Parent(u));
    s := Fq!0;
    for i in [1..n_half] do
        s +:= u[i] * v[n_half+i] - u[n_half+i] * v[i];
    end for;
    return s;
end function;

// --------------------------------------------------------------------
// Symplectic Gram–Schmidt: given vectors spanning a subspace on which
// the symplectic form is non-degenerate, return a hyperbolic basis
// [a_1, b_1, a_2, b_2, ..., a_e, b_e] with <a_i, b_i> = 1 and all
// other pairs orthogonal.
// --------------------------------------------------------------------
function SymplecticGramSchmidt(complement_basis, n_half)
    if #complement_basis eq 0 then return []; end if;
    Fq := BaseRing(Parent(complement_basis[1]));
    paired := [];
    remaining := complement_basis;
    while #remaining gt 0 do
        a := remaining[1];
        rest := [remaining[i] : i in [2..#remaining]];
        pivot := 0;
        inner := Fq!0;
        for i in [1..#rest] do
            ip := SymplecticInnerProd(a, rest[i], n_half);
            if ip ne Fq!0 then
                pivot := i; inner := ip; break;
            end if;
        end for;
        error if pivot eq 0,
            "Symplectic form degenerate on putative complement";
        b := (Fq!1 / inner) * rest[pivot];
        new_rest := [];
        for i in [1..#rest] do
            if i ne pivot then
                v := rest[i];
                v := v - SymplecticInnerProd(v, b, n_half) * a
                       + SymplecticInnerProd(v, a, n_half) * b;
                Append(~new_rest, v);
            end if;
        end for;
        Append(~paired, a); Append(~paired, b);
        remaining := new_rest;
    end while;
    return paired;
end function;

// --------------------------------------------------------------------
// Symplectic extension Theorem III.4 of arXiv:2405.15057.
// Returns (C_ext, e). C_ext is symplectic self-orthogonal in length
// 2*(n_half + e) and projects to C in the first 2*n_half coords.
// --------------------------------------------------------------------
function BuildSymplecticExtension(C, n_half)
    Fq := BaseRing(C);
    C_ps := SymplecticDualLocal(C);
    hull := C meet C_ps;
    k := Dimension(C); k_hull := Dimension(hull);
    two_e := k - k_hull;
    if two_e eq 0 then return C, 0; end if;        // already self-orthogonal
    error if two_e mod 2 ne 0,
        "Hull codimension must be even (symplectic theory says so)";
    e := two_e div 2;

    V := VectorSpace(Fq, 2*n_half);
    Ghull := BasisMatrix(hull);
    GC    := BasisMatrix(C);
    hull_vecs := [V!Ghull[i] : i in [1..k_hull]];
    C_vecs    := [V!GC[i]    : i in [1..k]];

    // Extend hull basis to a basis of C; collect 2e complement vectors.
    H_sub := sub<V | hull_vecs>;
    complement_basis := [];
    for v in C_vecs do
        if v notin H_sub then
            Append(~complement_basis, v);
            H_sub := sub<V | Basis(H_sub) cat [v]>;
            if #complement_basis eq two_e then break; end if;
        end if;
    end for;
    error if #complement_basis ne two_e,
        "Could not extend hull basis — check Dimension(C) and Dimension(hull)";

    paired := SymplecticGramSchmidt(complement_basis, n_half);

    // Embed into length 2*(n_half + e): layout
    //   (vX_1..vX_{n_half}, extX_1..extX_e | vZ_1..vZ_{n_half}, extZ_1..extZ_e)
    function Embed(v, ext_X_pos, ext_Z_pos)
        s := Eltseq(v);
        vX := s[1..n_half]; vZ := s[n_half+1..2*n_half];
        extX := [Fq!0 : _ in [1..e]];
        extZ := [Fq!0 : _ in [1..e]];
        if ext_X_pos gt 0 then extX[ext_X_pos] := Fq!1; end if;
        if ext_Z_pos gt 0 then extZ[ext_Z_pos] := Fq!1; end if;
        return vX cat extX cat vZ cat extZ;
    end function;

    basis_ext := [];
    for h in hull_vecs do
        Append(~basis_ext, Embed(h, 0, 0));
    end for;
    for i in [1..e] do
        a := paired[2*i-1]; b := paired[2*i];
        // a gets a Z-extension unit at position i,
        // b gets an X-extension unit at position i.
        // This kills <a_ext, b_ext> while preserving all other orthogonalities.
        Append(~basis_ext, Embed(a, 0, i));
        Append(~basis_ext, Embed(b, i, 0));
    end for;

    C_ext := LinearCode(Matrix(Fq, basis_ext));

    // Sanity check — fire loudly if the sign convention is off
    assert C_ext subset SymplecticDualLocal(C_ext);
    return C_ext, e;
end function;

// --------------------------------------------------------------------
// Additive Code Mapping
// --------------------------------------------------------------------
function SymplecticToAdditiveCode(C)
    Fq := BaseRing(C);
    q := #Fq;
    n_full := Length(C);
    n_half := n_full div 2;
    
    Fq2<w> := GF(q^2);
    G := BasisMatrix(C);
    
    rows := [];
    for i in [1..Nrows(G)] do
        row := [ Fq2!(G[i, j]) + w * Fq2!(G[i, n_half + j]) : j in [1..n_half] ];
        Append(~rows, row);
    end for;
    
    if #rows eq 0 then
        return AdditiveCode(Fq, ZeroMatrix(Fq2, 1, n_half));
    end if;
    return AdditiveCode(Fq, Matrix(Fq2, rows)); 
end function;

// --------------------------------------------------------------------
// Bounded & Exact Distance Calculators
// --------------------------------------------------------------------
function BoundedSymplecticWeight(C, max_w)
    if Dimension(C) eq 0 then return -1; end if;
    
    C_add := SymplecticToAdditiveCode(C);
    
    for w in [1..max_w] do
        w_words := Words(C_add, w : NumWords := 1); 
        if #w_words gt 0 then
            return w; 
        end if;
    end for;
    
    return max_w + 1;
end function;

function ExactSymplecticWeight(C, cap)
    if Dimension(C) eq 0 then return -1; end if;
    q := #BaseRing(C);
    k := Dimension(C);
    
    if q^k gt q^80 then 
        return BoundedSymplecticWeight(C, cap);
    end if;
    
    C_add := SymplecticToAdditiveCode(C);
    return MinimumWeight(C_add);
end function;

function SymplecticSetDiffWeight(C_large, C_small, cap)
    // Computes swt(C_large \ C_small) up to `cap`. Returns -1 if C_large
    // is zero, or cap+1 if no qualifying codeword exists at weight <= cap.
    if Dimension(C_large) eq 0 then return -1; end if;

    C_add_large := SymplecticToAdditiveCode(C_large);
    d_A := MinimumWeight(C_add_large);          // swt(A)
    
    if Dimension(C_small) eq 0 then return d_A; end if;

    // FAST PATH 1: C_large minimum weight is already beyond cap
    if d_A gt cap then return cap + 1; end if;
    
    C_add_small := SymplecticToAdditiveCode(C_small);
    d_B := MinimumWeight(C_add_small);          // swt(B)
    
    // FAST PATH: if swt(A) < swt(B), any min-wt word of A is not in B,
    // so swt(A \ B) = swt(A). No enumeration needed.
    if d_A lt d_B then return d_A; end if;
    
    // SLOW PATH: start at w = d_A (skip w < d_A entirely — A has nothing
    // there, and certainly A \ B has nothing).
    for w in [d_A..cap] do
        if w lt d_B then
            // any weight-w word of A is automatically not in B
            ws := Words(C_add_large, w : NumWords := 1);
            if #ws gt 0 then return w; end if;
        else
            // must enumerate and filter
            ws := Words(C_add_large, w);
            for v in ws do
                if v notin C_add_small then return w; end if;
            end for;
        end if;
    end for;
    return cap + 1;
end function;

// --------------------------------------------------------------------
// Bounds Lookup & Target Filter
// --------------------------------------------------------------------
function BoundsLookup(n, kq, q, global_bounds)
    
    is_def, bounds_q := IsDefined(global_bounds, q);
    if not is_def then return -1, -1; end if;

    is_def, row := IsDefined(bounds_q, n);
    if not is_def or (kq + 1) ge #row then return -1, -1; end if;
    
    entry := row[kq+1]; 
    if #entry eq 1 then return entry[1], entry[1]; else return entry[1], entry[2]; end if;
end function;

function HasTargetWindow(lo, hi, target_d)
    if lo eq -1 then return false; end if;
    if lo ge hi then return false; end if;
    return (lo lt target_d and target_d le hi) or (lo lt hi and hi le target_d);
end function;

function EffectiveCap(lo_c, hi_c, lo_p, hi_p, target_d, baseline_cap)
    cap := baseline_cap;
    if target_d eq -1 then return cap; end if;
    
    if (lo_c ne -1) and (lo_c lt hi_c) then
        if lo_c lt target_d and target_d le hi_c then cap := Max(cap, target_d);
        elif lo_c lt hi_c and hi_c le target_d then cap := Max(cap, hi_c); end if;
    end if;
    
    if (lo_p ne -1) and (lo_p lt hi_p) then
        if lo_p lt target_d and target_d le hi_p then cap := Max(cap, target_d);
        elif lo_p lt hi_p and hi_p le target_d then cap := Max(cap, hi_p); end if;
    end if;
    
    return cap;
end function;

// --------------------------------------------------------------------
// Quantum Parameter Engine 
// --------------------------------------------------------------------
function ComputeQuantumBounds(C, C_perp_s, C_sum, target_d, q, global_bounds)
    n_full := Length(C);
    n_half := n_full div 2;
    k := Dimension(C);
    
    inter := C meet C_perp_s;
    two_e := k - Dimension(inter);
    e := two_e div 2;
    
    self_orth := C subset C_perp_s;
    code_type := self_orth select "self-orthogonal" else "not-self-orthogonal";
    
    if self_orth then
        nq := n_half; kq := n_half - k;
    else
        nq := n_half + e; kq := n_half - k + e;
    end if;
    
    dc := -1; d_perp := -1; d_sum := -1; dq_lb := -1; dq_e := -1;
    skip_reason := "None"; achiev := "None";
    
    lo_c, hi_c := BoundsLookup(nq, kq, q, global_bounds);

    // Simple and direct format
    printf "(%o, %o) bounds: (%o, %o)\n", nq, kq, lo_c, hi_c;

    if target_d ne -1 then
        target_ok := HasTargetWindow(lo_c, hi_c, target_d);
        if not target_ok then
            skip_reason := Sprintf("target_d=%o: neither side has room for record", target_d);
            // return <code_type, self_orth, two_e, e_perp, dc, d_perp, d_sum, dq_lb, dq_lb_perp, nq, kq, nq_perp, kq_perp, skip_reason, achiev, achiev_perp>;
            return <code_type, self_orth, two_e, e ,dc, d_perp, d_sum, dq_lb, lo_c, hi_c, nq, kq, dq_e, achiev, skip_reason>;
        end if;
    else
        if (lo_c ne -1 and hi_c le 3) then
            skip_reason := "upper_bound<=3";
            // return <code_type, self_orth, two_e, e_perp, dc, d_perp, d_sum, dq_lb, dq_lb_perp, nq, kq, nq_perp, kq_perp, skip_reason, achiev, achiev_perp>;
            return <code_type, self_orth, two_e, e ,dc, d_perp, d_sum, dq_lb, lo_c, hi_c, nq, kq, dq_e, achiev, skip_reason>;
        end if;
    end if;
    
    print "check 1 ";
    cap := EffectiveCap(lo_c, hi_c, -1, -1, target_d, 4);
    print "check 2 dc start ";
    dc := ExactSymplecticWeight(C, cap);
    print "check 3 d prerp start ";
    d_perp := ExactSymplecticWeight(C_perp_s, cap);
    print "check 4  d sum start";
    d_sum := ExactSymplecticWeight(C_sum, cap);
    print "check 5 d sum end";

    // --- Unified distance refinement ---
    function PromoteToExact(C_stab, dq_lb_in, lo, hi)
        // Tries to compute exact quantum distance when bound has room.
        // C_stab must be symplectic self-orthogonal.
        if lo eq -1 or dq_lb_in eq -1 or lo ge hi then return dq_lb_in; end if;
        // if dq_lb_in lt lo then return dq_lb_in; end if;
        // Either dq_lb >= lo (matched/exceeded), exact computation worth it
        if dq_lb_in ge lo then
            if dq_lb_in gt lo and lo lt hi then 
                print "========================================= NEW RECORD";
            else 
                print "========================================= BEST KNOWN";
            end if;
        end if;

        if dq_lb_in lt lo then
             print "  [!] Lower bound not met (dq_lb_in < lo) — skipping exact computation";
             return dq_lb_in;
        end if;
        
        printf "  [!] Computing EXACT distance (dq_lb=%o, lo=%o, hi=%o)...\n", 
               dq_lb_in, lo, hi;
        Q := QuantumCode(BasisMatrix(C_stab) : ExtendedFormat := true);
        print "exact qtm distance start ";
        temp := MinimumWeight(Q);
        if temp gt dq_lb_in then 
            printf "  [!] Exact = %o exceeds lower bound %o\n", dq_e, dq_lb_in;
            // return dq_e;
        end if;
        return temp;
    end function;
    
    if self_orth then

        dq_lb := d_perp;
        dq_e := PromoteToExact(C, dq_lb, lo_c, hi_c);
        
    else  // Theorem III.4
        hull := C meet C_perp_s;
        
        // --- Step 1: SCREEN with cheap bound (no set-diff) ---
        screen := -1;
        if d_perp ne -1 and d_sum ne -1 then 
            screen := Min(d_perp, d_sum + 1); 
        end if;
        dq_lb := screen;

        // --- Step 3: PROMOTE to exact via C_ext when bound has room ---
        if (lo_c ne -1) and (lo_c lt hi_c) then
            try
                print "check 6 C ext START ";
                C_ext, e_val := BuildSymplecticExtension(C, n_half);
                printf "  [!] C_ext: [%o, %o] e=%o\n",
                        Length(C_ext), Dimension(C_ext), e_val;
                dq_e := PromoteToExact(C_ext, dq_lb, lo_c, hi_c);
            catch err
                printf "  [!] C_ext build failed: %o\n", err`Object;
            end try;
        end if;
    
    end if;

    if (lo_c ne -1) and (dq_lb ne -1) then
        if dq_lb eq lo_c then achiev := "matches best known lower bound"; end if;
        if dq_lb gt lo_c then achiev := "exceeds best known lower bound (NEW RECORD)"; end if;
    end if;

    return <code_type, self_orth, two_e, e ,dc, d_perp, d_sum,
            dq_lb, lo_c, hi_c, nq, kq, dq_e, achiev, skip_reason>;
end function;

// --------------------------------------------------------------------
// String Sanitizer for Machine Learning / GA Export
// Converts Magma's default "$.1" generator names into "x"
// --------------------------------------------------------------------
function CleanGenName(str)
    chars := Eltseq(str); // Break string into individual characters
    out_str := "";
    i := 1;
    while i le #chars do
        if i le #chars-2 and chars[i] eq "$" and chars[i+1] eq "." and chars[i+2] eq "1" then
            out_str *:= "x"; // Replace "$.1" with "x"
            i +:= 3;
        else
            out_str *:= chars[i];
            i +:= 1;
        end if;
    end while;
    return out_str;
end function;

function ComponentDistanceList(component_keys, component_dict)
    dists := [];
    for key in component_keys do
        M := Matrix(component_dict[key]);
        if Nrows(M) eq 0 then
            Append(~dists, -1);
        else
            Append(~dists, MinimumWeight(LinearCode(M)));
        end if;
    end for;
    return "[" cat Join([Sprint(d) : d in dists], ";") cat "]";
end function;

procedure ExportTrialToCSV(
    csv_path,
    trial,
    m_list,
    lambda_list,
    Q,
    n_half,
    dim_c,
    dim_sum,
    qinfo,
    G,
    scr,
    cr, 
    C_scr,
    C_cr
)

    //----------------------------------------
    // Unpack csvinfo
    //----------------------------------------

    n               := n_half;
    k               := dim_c;
    dc              := qinfo[5];
    k_perp          := 2*n-k;
    d_perp          := qinfo[6];
    k_sum           := dim_sum;
    d_sum           := qinfo[7];

    //----------------------------------------
    // Excel-friendly Strings & Lists
    //----------------------------------------

    m_str := "[" cat Join([Sprint(x) : x in m_list], ";") cat "]";
    lambda_str := "[" cat Join([Sprint(x) : x in lambda_list], ";") cat "]";

    // Save SCR and CR polynomial lists preserving order (Wrapped in cleaner)
    scr_str := CleanGenName("[" cat Join([ Sprint(f) : f in scr ], ";") cat "]");
    cr_str  := CleanGenName("[" cat Join([ Sprint(p) : p in cr ], ";") cat "]");

    // --- Format the Matrix G into a superlist ---
    rows_str_list := [];
    if Nrows(G) gt 0 then
        for i in [1..Nrows(G)] do
            row_seq := Eltseq(G[i]);
            row_str := "[" cat Join([Sprint(x) : x in row_seq], ";") cat "]";
            Append(~rows_str_list, row_str);
        end for;
    end if;
    G_str := "[" cat Join(rows_str_list, ";") cat "]";

    // --- Format C_scr components ---
    c_scr_parts := [];
    for f in scr do
        M := Matrix(C_scr[f]);
        r_list := [];
        for i in [1..Nrows(M)] do
            r_str := "[" cat Join([Sprint(x) : x in Eltseq(M[i])], ";") cat "]";
            Append(~r_list, r_str);
        end for;
        M_str := "[" cat Join(r_list, ";") cat "]";
        Append(~c_scr_parts, M_str);
    end for;
    // Wrap the final C_scr string in the cleaner
    C_scr_str := CleanGenName("[" cat Join(c_scr_parts, "|") cat "]");
    d_scr_str := ComponentDistanceList(scr, C_scr);

    // --- Format C_cr components ---
    c_cr_parts := [];
    for p in cr do
        M := Matrix(C_cr[p]); 
        r_list := [];
        for i in [1..Nrows(M)] do
            r_str := "[" cat Join([Sprint(x) : x in Eltseq(M[i])], ";") cat "]";
            Append(~r_list, r_str);
        end for;
        M_str := "[" cat Join(r_list, ";") cat "]";
        Append(~c_cr_parts, M_str);
    end for;
    // Wrap the final C_cr string in the cleaner
    C_cr_str := CleanGenName("[" cat Join(c_cr_parts, "|") cat "]");
    d_cr_str := ComponentDistanceList(cr, C_cr);
    //----------------------------------------
    // Build CSV row
    //----------------------------------------

    fmt :=
    "\"%o\",\"%o\",\"%o\",\"%o\"," cat // trial, Q, m_str, lambda_str (4)
    "\"%o\",\"%o\",\"%o\"," cat        // n, k, dc (3)
    "\"%o\",\"%o\"," cat               // k_perp, d_perp (2)
    "\"%o\",\"%o\"," cat               // k_sum, d_sum (2)
    "\"%o\"," cat                      // qinfo[1] (Code Type) (1)
    "\"%o\"," cat                      // qinfo[2] (Self Orth C) (1)
    "\"%o\",\"%o\"," cat               // qinfo[3], qinfo[4] (TwoE, E) (2)
    "\"%o\",\"%o\",\"%o\"," cat        // qinfo[11], qinfo[12], qinfo[13] (nq, kq, dq_e) (3)
    "\"%o\",\"%o\",\"%o\"," cat        // qinfo[8], qinfo[9], qinfo[10] (dq_lb, lo, hi) (3)
    "\"%o\"," cat                      // qinfo[14] (achiev) (1)
    "\"%o\",\"%o\"," cat               // scr_str, cr_str (2)
    "\"%o\",\"%o\",\"%o\",\"%o\",\"%o\""; // G_str, C_scr_str, d_scr_str, C_cr_str, d_cr_str (5)

    line := Sprintf(
        fmt,

        trial,
        Q,
        m_str,
        lambda_str,

        n,
        k,
        dc,

        k_perp,
        d_perp,

        k_sum,
        d_sum,

        qinfo[1],     // code type

        qinfo[2],     // self orth C

        qinfo[3],     // two_e
        qinfo[4],     // e

        qinfo[11],    // nq
        qinfo[12],    // kq
        qinfo[13],    // dq_e

        qinfo[8],     // dq_lb
        qinfo[9],     // lo
        qinfo[10],    // hi

        qinfo[14],    // achiev

        scr_str,      // List of SCR polynomials
        cr_str,       // List of CR polynomial pairs

        G_str,        
        C_scr_str,    // Matrices mapped 1:1 to scr_str
        d_scr_str,    // Distances mapped 1:1 to scr_str
        C_cr_str,     // Matrices mapped 1:1 to cr_str
        d_cr_str      // Distances mapped 1:1 to cr_str
    );

    PrintFile(csv_path, line);

end procedure;
