// ====================================================================
// validate1.m — Validate constituents + reconstruction round-trip
// ====================================================================

load "factor_field_vs.m";
load "constituents.m";
load "reconstruction.m";

CONFIGS := [
    <2, [5, 5], [1, 1]>,     
    <2, [7],    [1]>,         
    <3, [4],    [2]>,         
    <5, [3],    [2]>,         
    <2, [3, 5], [1, 1]>       
];

NUM_TRIALS := 5;

function SymplecticDual(C)
    Fq := BaseRing(C);
    n := Length(C);
    n2 := n div 2;
    J := ZeroMatrix(Fq, n, n);
    for i in [1..n2] do
        J[i, n2+i] := 1;
        J[n2+i, i] := -1;
    end for;
    G := BasisMatrix(C);
    if Nrows(G) eq 0 then return LinearCode(ZeroMatrix(Fq, 1, n)); end if;
    M := G * J;
    return LinearCode(NullSpace(Transpose(M)));
end function;

function BuildCode(Fq, n, words)
    valid_words := [];
    for w in words do
        seq := Eltseq(w);
        is_zero := true;
        for x in seq do if x ne 0 then is_zero := false; break; end if; end for;
        if not is_zero then Append(~valid_words, seq); end if;
    end for;
    if #valid_words eq 0 then return LinearCode(ZeroMatrix(Fq, 1, n)); end if;
    return LinearCode(Matrix(Fq, valid_words));
end function;

function TwistedShift(g, full_m, full_lam, Fq)
    seq := Eltseq(g);
    out := [];
    pos := 1;
    for i in [1..#full_m] do
        lam := Fq ! full_lam[i];
        mi := full_m[i];
        block := seq[pos .. pos + mi - 1];
        shifted_block := [ lam * block[mi] ] cat block[1 .. mi - 1];
        out cat:= shifted_block;
        pos +:= mi;
    end for;
    return VectorSpace(Fq, #seq) ! out;
end function;

function IsMT(C, full_m, full_lam, Fq)
    for row in Basis(C) do
        sh := TwistedShift(row, full_m, full_lam, Fq);
        if sh notin C then return false; end if;
    end for;
    return true;
end function;

function ExtractConstituents(C, fac, eps, F_fields, full_m)
    ell2 := #full_m;
    result := AssociativeArray();
    for f in fac do
        Fw := F_fields[f];
        if Degree(f) eq 1 then alpha_w := Fw ! (-Coefficient(f, 0)); else alpha_w := Fw.1; end if;
        Vw := VectorSpace(Fw, ell2);
        eps_f := eps[f];
        
        eval_vecs := [];
        for row in Basis(C) do
            pos := 1;
            vec := [];
            for i in [1..ell2] do
                mi := full_m[i];
                if eps_f[i] eq 1 then
                    val := Fw!0;
                    alpha_pow := Fw!1;
                    for j in [0..mi-1] do
                        val +:= Fw!(row[pos + j]) * alpha_pow;
                        alpha_pow *:= alpha_w;
                    end for;
                else val := Fw!0; end if;
                Append(~vec, val);
                pos +:= mi;
            end for;
            Append(~eval_vecs, Vw ! vec);
        end for;
        if #eval_vecs gt 0 then Cw := sub<Vw | eval_vecs>; basis := [ Eltseq(b) : b in Basis(Cw) ]; else basis := []; end if;
        if #basis eq 0 then basis := [ [ Fw!0 : _ in [1..ell2] ] ]; end if;
        result[f] := basis;
    end for;
    return result;
end function;

function ExtractConstituentsAlt(C_w_dict, scr, cr_pairs, F_scr, F_cr, fac, eps, F_fields, full_m, m_list, lambda_list, q)
    ell := #m_list;
    total := 2 * ell;
    _, weights_int := ComputeWeights(m_list, lambda_list, q);
    weights_full := weights_int cat weights_int;
    
    result := AssociativeArray();
    processed_cr := {};
    Fq := GF(q);
    
    // --- SCR Factors (tau_w inherently applied via J_w) ---
    for f in scr do
        Ff := F_scr[f];
        active_L1 := [ i : i in [1..ell] | eps[f][i] eq 1 ];
        active_L2 := [ ell + i : i in [1..ell] | eps[f][ell + i] eq 1 ];
        k := #active_L1;
        if k eq 0 then result[f] := [ [ Ff!0 : _ in [1..total] ] ]; continue; end if;
        
        w_active := [ weights_full[i] : i in active_L1 ];
        V_2k := VectorSpace(Ff, 2 * k);
        J_w := ZeroMatrix(Ff, 2 * k, 2 * k);
        for j in [1..k] do
            J_w[j, k + j] := Ff!w_active[j];
            J_w[k + j, j] := Ff!(-w_active[j]);
        end for;
        
        is_def, Cw_basis := IsDefined(C_w_dict, f);
        G_rows := [];
        if is_def then
            for vec in Cw_basis do
                row := [ Ff!(vec[i]) : i in active_L1 ] cat [ Ff!(vec[i]) : i in active_L2 ];
                is_zero := true;
                for x in row do if x ne Ff!0 then is_zero := false; break; end if; end for;
                if not is_zero then Append(~G_rows, row); end if;
            end for;
        end if;
        
        if #G_rows eq 0 then
            D_basis := [ Eltseq(b) : b in Basis(V_2k) ];
        else
            G_f := Matrix(Ff, G_rows);
            M := G_f * J_w;
            K_space := NullSpace(Transpose(M));
            sigma_vecs := [];
            for kv in Basis(K_space) do Append(~sigma_vecs, CRIsomorphismVec(Eltseq(kv), f, Ff)); end for;
            if #sigma_vecs gt 0 then
                D_f := sub<V_2k | sigma_vecs>;
                D_basis := [ Eltseq(b) : b in Basis(D_f) ];
            else D_basis := []; end if;
        end if;
        
        D_ext := [];
        for row in D_basis do
            ext := [ Ff!0 : _ in [1..total] ];
            for j in [1..k] do ext[active_L1[j]] := row[j]; ext[active_L2[j]] := row[k + j]; end for;
            Append(~D_ext, ext);
        end for;
        if #D_ext eq 0 then D_ext := [ [ Ff!0 : _ in [1..total] ] ]; end if;
        result[f] := D_ext;
    end for;
    
    // --- CR Pairs (Explicitly mapping tau_w(a, b) = (b, -a) ) ---
    for pair in cr_pairs do
        f := pair[1]; g := pair[2];
        if f in processed_cr then continue; end if;
        Include(~processed_cr, f); Include(~processed_cr, g);
        
        Ff := F_cr[f]; Fg := F_cr[g];
        active_f := [ i : i in [1..total] | eps[f][i] eq 1 ];
        active_g := [ i : i in [1..total] | eps[g][i] eq 1 ];
        tau_v := #active_f;
        w_kv := [ weights_full[i] : i in active_f ];
        w_kvg := [ weights_full[i] : i in active_g ];
        Vf := VectorSpace(Ff, tau_v); Vg := VectorSpace(Fg, tau_v);
        
        function ToSubspace(F_field, V_space, raw_vecs, active_pos)
            rows := [];
            for vec in raw_vecs do
                row := [ F_field!(vec[i]) : i in active_pos ];
                is_zero := true;
                for x in row do if x ne F_field!0 then is_zero := false; break; end if; end for;
                if not is_zero then Append(~rows, V_space ! row); end if;
            end for;
            if #rows eq 0 then return sub<V_space | []>; end if;
            return sub<V_space | rows>;
        end function;
        
        is_def_f, Cw_f := IsDefined(C_w_dict, f); if not is_def_f then Cw_f := []; end if;
        is_def_g, Cw_g := IsDefined(C_w_dict, g); if not is_def_g then Cw_g := []; end if;
        
        Cf := ToSubspace(Ff, Vf, Cw_f, active_f);
        Cg := ToSubspace(Fg, Vg, Cw_g, active_g);
        
        Cf_perp := WeightedOrthogonalComplement(Vf, Cf, w_kv, Ff);
        Cg_perp := WeightedOrthogonalComplement(Vg, Cg, w_kvg, Fg);
        
        basis_g := [];
        for v in Basis(Cf_perp) do
            ext_f := [ Ff!0 : _ in [1..total] ];
            for j in [1..#active_f] do ext_f[active_f[j]] := Eltseq(v)[j]; end for;
            ext_g := CRIsomorphismVec(ext_f, g, Fg); // Map
            tau_g := [ Fg!0 : _ in [1..total] ]; // Tau
            for i in [1..ell] do tau_g[i] := ext_g[ell + i]; tau_g[ell + i] := -ext_g[i]; end for;
            Append(~basis_g, tau_g);
        end for;
        
        basis_f := [];
        for v in Basis(Cg_perp) do
            ext_g := [ Fg!0 : _ in [1..total] ];
            for j in [1..#active_g] do ext_g[active_g[j]] := Eltseq(v)[j]; end for;
            ext_f := CRIsomorphismVec(ext_g, f, Ff); // Map
            tau_f := [ Ff!0 : _ in [1..total] ]; // Tau
            for i in [1..ell] do tau_f[i] := ext_f[ell + i]; tau_f[ell + i] := -ext_f[i]; end for;
            Append(~basis_f, tau_f);
        end for;
        
        if #basis_f eq 0 then basis_f := [ [ Ff!0 : _ in [1..total] ] ]; end if;
        if #basis_g eq 0 then basis_g := [ [ Fg!0 : _ in [1..total] ] ]; end if;
        
        result[f] := basis_f; result[g] := basis_g;
    end for;
    return result;
end function;

function RunTrial(q, m_list, lambda_list, trial_num)
    Fq := GF(q);
    full_m := m_list cat m_list;
    full_lam := lambda_list cat [ (Fq!l)^(-1) : l in lambda_list ];
    inv_lam := [ (Fq!l)^(-1) : l in lambda_list ];
    full_inv_lam := inv_lam cat lambda_list;
    n_full := &+full_m;
    
    scr, cr, cr_pairs, fac, eps, F_scr, F_cr_pair, F_cr := FactoriseAndBuildFields(full_m, full_lam, q);
    
    F_fields := AssociativeArray();
    for f in scr do F_fields[f] := F_scr[f]; end for;
    for f in cr do F_fields[f] := F_cr[f]; end for;
    
    C_scr, C_cr := MakeConstituents(scr, cr_pairs, eps, F_scr, F_cr, q, m_list, lambda_list);
    C_w_dict := AssociativeArray();
    for k in Keys(C_scr) do C_w_dict[k] := C_scr[k]; end for;
    for k in Keys(C_cr) do C_w_dict[k] := C_cr[k]; end for;
    
    words := ReconstructMTCode(q, full_m, fac, C_w_dict, F_fields);
    C_recon := BuildCode(Fq, n_full, words);
    if Dimension(C_recon) eq 0 then return <trial_num, "SKIP", 0,0,0,0, false,false,false,false,false,false>; end if;
    
    C_perp := SymplecticDual(C_recon);
    D_w_dict := ExtractConstituents(C_perp, fac, eps, F_fields, full_m);
    words_perp := ReconstructMTCode(q, full_m, fac, D_w_dict, F_fields);
    C_perp_recon := BuildCode(Fq, n_full, words_perp);
    
    check_A := IsMT(C_recon, full_m, full_lam, Fq);
    check_B_same := IsMT(C_perp, full_m, full_lam, Fq);
    check_B_inv := IsMT(C_perp, full_m, full_inv_lam, Fq);
    check_C := (Dimension(C_perp_recon) gt 0) and (C_perp eq C_perp_recon);
    
    D_w_dict_alt := ExtractConstituentsAlt(C_w_dict, scr, cr_pairs, F_scr, F_cr, fac, eps, F_fields, full_m, m_list, lambda_list, q);
    words_perp_alt := ReconstructMTCode(q, full_m, fac, D_w_dict_alt, F_fields);
    C_perp_recon_alt := BuildCode(Fq, n_full, words_perp_alt);
    
    check_E := (Dimension(C_perp_recon_alt) gt 0) and (C_perp eq C_perp_recon_alt);
    check_D := C_recon subset C_perp;
    
    return <trial_num, "OK", Dimension(C_recon), Dimension(C_perp), Dimension(C_perp_recon), Dimension(C_perp_recon_alt), check_A, check_B_same, check_B_inv, check_C, check_D, check_E>;
end function;

print "========================================================================";
print "VALIDATE1: constituent extraction + reconstruction round-trip";
print "========================================================================";

overall_pass := true;
for config in CONFIGS do
    q := config[1]; m_list := config[2]; lambda_list := config[3];
    Fq := GF(q);
    full_lam := lambda_list cat [ (Fq!l)^(-1) : l in lambda_list ];
    
    printf "\nConfig  q=%o  M=%o  Λ=%o\n", q, m_list, lambda_list;
    printf "  full Λ=%o  n_half=%o  n_full=%o\n\n", full_lam, &+m_list, 2*(&+m_list);
    
    config_ok := true;
    for t in [1..NUM_TRIALS] do
        try
            res := RunTrial(q, m_list, lambda_list, t);
            if res[2] eq "SKIP" then printf "  Trial %o: SKIP (zero C)\n", t; continue; end if;
            
            A  := res[7] select "PASS" else "FAIL";
            Bs := res[8] select "PASS" else "FAIL";
            Bi := res[9] select "PASS" else "FAIL";
            C  := res[10] select "PASS" else "FAIL";
            D  := res[11] select "PASS" else "no";
            E  := res[12] select "PASS" else "FAIL";
            
            b_note := "";
            if res[8] and not res[9] then b_note := " C^⊥S=(Λ,Λ⁻¹)-MT [same as C]";
            elif res[9] and not res[8] then b_note := " C^⊥S=(Λ⁻¹,Λ)-MT [swapped]";
            elif res[8] and res[9] then b_note := " C^⊥S=both [Λ=Λ⁻¹]";
            else b_note := " C^⊥S=NEITHER"; end if;
            
            trial_ok := res[7] and (res[8] or res[9]) and res[10] and res[12];
            flag := trial_ok select "PASS" else "FAIL";
            
            printf "  [%o] Trial %o: k=%o, k_⊥=%o, k_⊥_recon=%o, k_⊥_alt=%o  A(C MT)=%o B_same=%o B_inv=%o%o  C(round-trip)=%o  D(C⊆C^⊥S)=%o  E(analytic dual)=%o\n",
                   flag, t, res[3], res[4], res[5], res[6], A, Bs, Bi, b_note, C, D, E;
                   
            if not trial_ok then config_ok := false; end if;
            
        catch e
            printf "  Trial %o: ERROR — %o\n", t, e`Object;
            config_ok := false;
        end try;
    end for;
    if not config_ok then overall_pass := false; end if;
end for;

print "\n========================================================================";
if overall_pass then print "OVERALL: ALL PASS"; else print "OVERALL: SOME FAILURES"; end if;
print "========================================================================";          
            
// // printf "  [%o] Trial %o: k=%o, k_⊥=%o, k_⊥_recon=%o, k_⊥_alt=%o  A(C MT)=%o B_same=%o B_inv=%o%o  C(round-trip)=%o  D(C⊆C^⊥S)=%o  E(analytic dual)=%o\n",
// //        flag, t, res[3], res[4], res[5], res[6], A, Bs, Bi, b_note, C, D, E;
// // Line 1: Trial info and k-parameters
// printf "  [%-4o] Trial %2o: k=%-2o  k_⊥=%-2o  k_⊥_recon=%-2o  k_⊥_alt=%-2o\n", 
//     flag, t, res[3], res[4], res[5], res[6];

// // Line 2: The first batch of test results
// printf "         A(C MT)=%-4o  B_same=%-4o  B_inv=%-4o %o\n", 
//     A, Bs, Bi, b_note;

// // Line 3: The remaining test results
// printf "         C(round-trip)=%-4o  D(C⊆C^⊥S)=%-3o  E(analytic dual)=%-4o\n", 
//     C, D, E;

// // Optional: Add a separator between trials for even better scanning
// printf "------------------------------------------------------------------------\n";
       