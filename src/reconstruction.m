// ====================================================================
// Reconstruct a Lambda-MT code using Theorem 6.2
// ====================================================================

procedure LogReconstructionRoot(msg, RootLogPath, PrintRoots)
    if PrintRoots then
        print msg;
    end if;
    if RootLogPath ne "" then
        PrintFile(RootLogPath, msg);
    end if;
end procedure;

function ReconstructMTCode(q, m_list, fac, C_w_dict, F_fields : RootMap := 0, RootLogPath := "", PrintRoots := false)
    Fq := GF(q);
    ell := #m_list;
    n := &+m_list; 
    
    basis_codewords := [];
    use_custom_roots := Type(RootMap) eq Assoc;
    
    for f in fac do
        is_defined, Cw_basis := IsDefined(C_w_dict, f);
        if not is_defined or #Cw_basis eq 0 then continue; end if;
        
        Fw := F_fields[f];
        
        if use_custom_roots and IsDefined(RootMap, f) then
            alpha_w := RootMap[f];
            root_source := "custom";
        else
            // Safely extract the exact root without triggering Frobenius conjugates.
            if Degree(f) eq 1 then
                alpha_w := Fw ! (-Coefficient(f, 0));
            else
                alpha_w := Fw.1;
            end if;
            root_source := "default";
        end if;

        LogReconstructionRoot(
            Sprintf("  [reconstruction-root] factor f=%o, %o alpha=%o used in Theorem 6.2 trace", f, root_source, alpha_w),
            RootLogPath,
            PrintRoots
        );
        
        d := Degree(f);
        f_basis := [ alpha_w^r : r in [0..d-1] ];
        
        for basis_vec in Cw_basis do
            is_zero := true;
            for x in basis_vec do if x ne Fw!0 then is_zero := false; break; end if; end for;
            if is_zero then continue; end if;
            
            for gamma in f_basis do
                delta_w := [ gamma * Fw!x : x in basis_vec ];
                
                vec := [];
                for i in [1..ell] do
                    mi := m_list[i];
                    delta_wi := delta_w[i];
                    inv_mi := Fq!1 / Fq!mi; 
                    
                    for j in [0..mi-1] do
                        if delta_wi eq Fw!0 then
                            Append(~vec, Fq!0);
                        else
                            term := delta_wi * (alpha_w^(-j));
                            s := Trace(term, Fq);
                            Append(~vec, inv_mi * s);
                        end if;
                    end for;
                end for;
                V_full := VectorSpace(Fq, n);
                Append(~basis_codewords, V_full ! vec);
            end for;
        end for;
    end for;
    
    return basis_codewords;
end function;

// // ====================================================================
// // Reconstruct a Lambda-MT code using Theorem 6.2 
// // ====================================================================

// // Notice the colon ':' which denotes optional parameters in Magma
// function ReconstructMTCode(q, m_list, fac, C_w_dict, F_fields : RootMap := 0, PrintRoots := false)
//     Fq := GF(q);
//     ell := #m_list;
//     n := &+m_list; 
    
//     basis_codewords := [];
    
//     // Magma's way of checking "if root_map is not None"
//     use_custom_roots := Type(RootMap) eq Assoc;
    
//     for f in fac do
//         is_defined, Cw_basis := IsDefined(C_w_dict, f);
//         if not is_defined or #Cw_basis eq 0 then continue; end if;
        
//         Fw := F_fields[f];
        
//         // ------------------------------------------------------------
//         // ROOT SELECTION LOGIC
//         // ------------------------------------------------------------
//         if use_custom_roots and IsDefined(RootMap, f) then
//             // 1. Use the injected varying root
//             alpha_w := RootMap[f];
//             if PrintRoots then
//                 printf "Using custom root for f(x) = %o : %o\n", f, alpha_w;
//             end if;
//         else
//             // 2. Default Procedure: Safely extract the exact standard root
//             if Degree(f) eq 1 then
//                 alpha_w := Fw ! (-Coefficient(f, 0));
//             else
//                 alpha_w := Fw.1;
//             end if;
//             if PrintRoots then
//                 printf "Using default root for f(x) = %o : %o\n", f, alpha_w;
//             end if;
//         end if;
//         // ------------------------------------------------------------
        
//         d := Degree(f);
//         f_basis := [ alpha_w^r : r in [0..d-1] ];
        
//         for basis_vec in Cw_basis do
//             is_zero := true;
//             // Changed variable from 'x' to 'val' to prevent shadowing P<x>
//             for val in basis_vec do if val ne Fw!0 then is_zero := false; break; end if; end for;
//             if is_zero then continue; end if;
            
//             for gamma in f_basis do
//                 delta_w := [ gamma * Fw!val : val in basis_vec ];
                
//                 vec := [];
//                 for i in [1..ell] do
//                     mi := m_list[i];
//                     delta_wi := delta_w[i];
//                     inv_mi := Fq!1 / Fq!mi; 
                    
//                     for j in [0..mi-1] do
//                         if delta_wi eq Fw!0 then
//                             Append(~vec, Fq!0);
//                         else
//                             term := delta_wi * (alpha_w^(-j));
//                             s := Trace(term, Fq);
//                             Append(~vec, inv_mi * s);
//                         end if;
//                     end for;
//                 end for;
//                 V_full := VectorSpace(Fq, n);
//                 Append(~basis_codewords, V_full ! vec);
//             end for;
//         end for;
//     end for;
    
//     return basis_codewords;
// end function;
