// ====================================================================
// Constituent code construction for symplectic MT code search
// ====================================================================

function ComputeWeights(m_list, lambda_list, q)
    Fq := GF(q);
    lam_orders := [];
    for lam in lambda_list do
        fl := Fq!lam;
        if fl eq 0 then error "twist parameter must be nonzero"; end if;
        if fl eq 1 then Append(~lam_orders, 1); else Append(~lam_orders, Order(fl)); end if;
    end for;
    periods := [ m_list[i] * lam_orders[i] : i in [1..#m_list] ];
    m_val := periods[1];
    for i in [2..#periods] do m_val := Lcm(m_val, periods[i]); end for;
    weights := [ m_val div m_list[i] : i in [1..#m_list] ];
    return m_val, weights;
end function;

function CRIsomorphism(element, g, Fg)
    if element eq 0 then return Fg!0; end if;
    coeffs := Eltseq(element); 
    if Degree(g) eq 1 then w := Fg ! (-Coefficient(g, 0)); else w := Fg.1; end if;
    w_inv := Fg!1 / w;
    result := Fg!0;
    w_inv_pow := Fg!1;
    for c in coeffs do
        result +:= (Fg ! c) * w_inv_pow;
        w_inv_pow *:= w_inv;
    end for;
    return result;
end function;

function CRIsomorphismVec(vec, g, Fg)
    return [ CRIsomorphism(v, g, Fg) : v in vec ];
end function;

function WeightedOrthogonalComplement(V, C, weights, Ff)
    if Dimension(C) eq 0 then return V; end if;
    G := BasisMatrix(C);
    W := DiagonalMatrix(Ff, [ Ff!w : w in weights ]);
    M := G * W;
    return NullSpace(Transpose(M)); 
end function;

function RandomSubspace(V, max_dim)
    dim := Dimension(V);
    if dim eq 0 then return sub<V | []>; end if;
    limit := Min(dim, max_dim);
    k := Random(0, limit); 
    if k eq 0 then return sub<V | []>; end if;
    
    basis := [];
    attempts := 0;
    // while #basis lt k and attempts lt 1000 do
    while #basis lt k do
        attempts +:= 1;
        v := Random(V);
        if v eq V!0 then continue; end if;
        temp := basis cat [v];
        if Dimension(sub<V | temp>) eq #temp then
            Append(~basis, v);
            attempts := 0;
        end if;
    end while;
    
    return sub<V | basis>;
end function;

function RandomWeightedSelfSymplecticSubspace(V_2k, weights_k, use_sigma, f)
    k := #weights_k;
    Ff := BaseRing(V_2k);
    
    J_w := ZeroMatrix(Ff, 2*k, 2*k);
    for j in [1..k] do
        J_w[j, k+j] := Ff!weights_k[j];
        J_w[k+j, j] := Ff!(-weights_k[j]);
    end for;
    
    target_dim := Random(0, k); 
    if target_dim eq 0 then return sub<V_2k | []>; end if;
    
    basis := [];
    attempts := 0;
    
    // Iteratively build the self-orthogonal subspace vector by vector
    while #basis lt target_dim and attempts lt 1000 do
        attempts +:= 1;
        v := Random(V_2k);
        if v eq V_2k!0 then continue; end if;
        
        v_mat := Matrix(Ff, 1, 2*k, Eltseq(v));
        
        // 1. Check if vector is isotropic to itself
        is_isotropic := true;
        if use_sigma then
            v_sig := Matrix(Ff, 1, 2*k, [ CRIsomorphism(x, f, Ff) : x in Eltseq(v) ]);
            if (v_mat * J_w * Transpose(v_sig))[1,1] ne Ff!0 then is_isotropic := false; end if;
        else
            if (v_mat * J_w * Transpose(v_mat))[1,1] ne Ff!0 then is_isotropic := false; end if;
        end if;
        
        if not is_isotropic then continue; end if;
        
        // 2. Check if orthogonal to all existing basis vectors
        is_orth := true;
        for b in basis do
            b_mat := Matrix(Ff, 1, 2*k, Eltseq(b));
            if use_sigma then
                v_sig := Matrix(Ff, 1, 2*k, [ CRIsomorphism(x, f, Ff) : x in Eltseq(v) ]);
                b_sig := Matrix(Ff, 1, 2*k, [ CRIsomorphism(x, f, Ff) : x in Eltseq(b) ]);
                if (b_mat * J_w * Transpose(v_sig))[1,1] ne Ff!0 then is_orth := false; break; end if;
                if (v_mat * J_w * Transpose(b_sig))[1,1] ne Ff!0 then is_orth := false; break; end if;
            else
                if (b_mat * J_w * Transpose(v_mat))[1,1] ne Ff!0 then is_orth := false; break; end if;
                if (v_mat * J_w * Transpose(b_mat))[1,1] ne Ff!0 then is_orth := false; break; end if;
            end if;
        end for;
        
        if not is_orth then continue; end if;
        
        // 3. Ensure linear independence
        temp_basis := basis cat [v];
        if Dimension(sub<V_2k | temp_basis>) eq #temp_basis then
            Append(~basis, v);
            attempts := 0; // Reset for the next vector
        end if;
    end while;
    
    return sub<V_2k | basis>;
end function;

function MakeConstituents(scr, cr_pairs, eps, F_scr, F_cr, q, m_list, lambda_list)
    ell := #m_list;
    total := 2 * ell;
    _, weights_int := ComputeWeights(m_list, lambda_list, q);
    weights_full := weights_int cat weights_int;
    
    C_scr := AssociativeArray();
    C_cr := AssociativeArray();
    processed_cr := {};
    
    idp_factor_set := false;
    idp_factor := 0;
    if #scr gt 0 then
        idp_factor := Random(scr);
        idp_factor_set := true;
    end if;

    // --- SCR FACTORS ---
    for f in scr do
        Ff := F_scr[f];
        active_L1 := [ i : i in [1..ell] | eps[f][i] eq 1 ];
        active_L2 := [ ell + i : i in [1..ell] | eps[f][ell + i] eq 1 ];
        k := #active_L1;
        
        V_2k := VectorSpace(Ff, 2 * k);
        w_active := [ weights_int[i] : i in active_L1 ];
        
        if idp_factor_set and f eq idp_factor then
            C := RandomSubspace(V_2k, 2*k); 
        else
            use_sigma := Degree(f) gt 1;
            C := RandomWeightedSelfSymplecticSubspace(V_2k, w_active, use_sigma, f);
        end if;
        
        basis_ext := [];
        for v in Basis(C) do
            v_seq := Eltseq(v);
            ext_v := [ Ff!0 : _ in [1..total] ];
            for j in [1..k] do
                ext_v[active_L1[j]] := v_seq[j];
                ext_v[active_L2[j]] := v_seq[k + j];
            end for;
            Append(~basis_ext, ext_v);
        end for;
        
        if #basis_ext eq 0 then basis_ext := [ [ Ff!0 : _ in [1..total] ] ]; end if;
        C_scr[f] := basis_ext;
    end for;

    // --- CR PAIRS ---
    for pair in cr_pairs do
        f := pair[1]; g := pair[2];
        if f in processed_cr then continue; end if;
        Include(~processed_cr, f); Include(~processed_cr, g);
        
        Ff := F_cr[f]; Fg := F_cr[g];
        active_f := [ i : i in [1..total] | eps[f][i] eq 1 ];
        active_g := [ i : i in [1..total] | eps[g][i] eq 1 ];
        tau_v := #active_f;
        w_kv := [ weights_full[i] : i in active_f ];
        
        Vf := VectorSpace(Ff, tau_v);
        Cf := RandomSubspace(Vf, tau_v);
        Cf_perp_w := WeightedOrthogonalComplement(Vf, Cf, w_kv, Ff);
        W := RandomSubspace(Cf_perp_w, Dimension(Cf_perp_w)); 
        
        basis_f := [];
        for v in Basis(Cf) do
            ext := [ Ff!0 : _ in [1..total] ];
            for j in [1..tau_v] do ext[active_f[j]] := Eltseq(v)[j]; end for;
            Append(~basis_f, ext);
        end for;
        
        basis_g := [];
        for v in Basis(W) do
            ext_f := [ Ff!0 : _ in [1..total] ];
            for j in [1..tau_v] do ext_f[active_f[j]] := Eltseq(v)[j]; end for;
            ext_g := CRIsomorphismVec(ext_f, g, Fg);
            
            tau_g := [ Fg!0 : _ in [1..total] ];
            for i in [1..ell] do
                tau_g[i] := ext_g[ell + i];
                tau_g[ell + i] := -ext_g[i];
            end for;
            Append(~basis_g, tau_g);
        end for;
        
        if #basis_f eq 0 then basis_f := [ [ Ff!0 : _ in [1..total] ] ]; end if;
        if #basis_g eq 0 then basis_g := [ [ Fg!0 : _ in [1..total] ] ]; end if;
        
        C_cr[f] := basis_f; C_cr[g] := basis_g;
    end for;

    return C_scr, C_cr;
end function;