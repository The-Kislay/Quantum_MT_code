Q_VAL := 4;
Fq := GF(Q_VAL);

mt_pairs := [
    <[1,9,9],   [Fq.1,   1, 1]>,
    <[1,9,9],   [Fq.1^2, 1, 1]>,

    <[3,9,9],   [Fq.1,   1, 1]>,
    <[3,9,9],   [Fq.1^2, 1, 1]>,

    <[1,15,15], [Fq.1,   1, 1]>,
    <[1,15,15], [Fq.1^2, 1, 1]>,

    <[5,15,15], [Fq.1,   1, 1]>,
    <[5,15,15], [Fq.1^2, 1, 1]>,

    <[1,21,21], [Fq.1,   1, 1]>,
    <[1,21,21], [Fq.1^2, 1, 1]>,

    <[7,21,21], [Fq.1,   1, 1]>,
    <[7,21,21], [Fq.1^2, 1, 1]>,

    <[1,27,27], [Fq.1,   1, 1]>,
    <[1,27,27], [Fq.1^2, 1, 1]>,

    <[3,27,27], [Fq.1,   1, 1]>,
    <[3,27,27], [Fq.1^2, 1, 1]>
];
load "search_math_2.m";
SetColumns(0);
// --------------------------------------------------------------------
// User Configuration
// --------------------------------------------------------------------
M_LIST_LENGTH := 3;
TARGET_D := 10;
MAX_TRIALS := 10000; // Magma doesn't handle Ctrl+C gracefully in loops, so we bound it

System("mkdir -p results/search1/");
csv_path_ga := "results/search1/data_ga.csv";

// This MUST be on a single, continuous line in your editor:
PrintFile(csv_path_ga, "Trial,Q,M_List,Lambda_List,n_half,k,d,k_perp,d_perp,k_sum,d_sum,CodeType,SelfOrth_C,TwoE,E,nq,kq,dq_exact,dq_lb,lo,hi,Achiev,SCR,CR,G_Matrix,C_scr,d_scr,C_cr,d_cr");

for pair in mt_pairs do
    m_list := pair[1];
    lambda_list := pair[2];
    n_half := &+m_list;
    
    if n_half gt 60 then continue; end if;

    // ====================================================================
    // Dynamic File Saving (Named by Parameters)
    // ====================================================================

    // 1. Convert the lists into underscore-separated strings
    m_str := Join([Sprint(x) : x in m_list], "_");
    lam_str := Join([Sprint(x) : x in lambda_list], "_");

    // 2. Create the precise folder name
    run_id := Sprintf("M_%o_lam_%o_q%o", m_str, lam_str, Q_VAL);

    // 3. Create the directories (FIXED: Both are now pointing to search1)
    System(Sprintf("mkdir -p results/search1/%o/", run_id));
    System("mkdir -p results/search1/processed/"); // No Sprintf needed here since there are no %o variables

    // 4. Assign the dynamic paths
    mt_codes_path := Sprintf("results/search1/%o/mt_codes.txt", run_id);
    output_path   := Sprintf("results/search1/%o/output.txt", run_id);
    csv_path      := Sprintf("results/search1/%o/data.csv", run_id);

    // 5. Initialize the CSV header (FIXED: Single line, removed the double comma)
    PrintFile(csv_path, "Trial,Q,M_List,Lambda_List,n_half,k,d,k_perp,d_perp,k_sum,d_sum,CodeType,SelfOrth_C,TwoE,E,nq,kq,dq_exact,dq_lb,lo,hi,Achiev,SCR,CR,G_Matrix,C_scr,d_scr,C_cr,d_cr");

    printf "[startup] Outputs will be safely saved to:\n  -> %o\n", run_id;
    // ====================================================================

    // FIXED: Points to search1 to match the mkdir command
    state_file := Sprintf("results/search1/processed/M_%o_lam_%o_q%o_d%o.txt", m_str, lam_str, Q_VAL, TARGET_D);

    // --------------------------------------------------------------------
    // Persistence / Deduplication
    // --------------------------------------------------------------------
    seen_signatures := {};

    // Load previous state if it exists
    try
        state_str := Read(state_file);
        lines := Split(state_str, "\n");
        for line in lines do Include(~seen_signatures, line); end for;
        printf "[startup] loaded %o prior signatures for n_half=%o.\n", #seen_signatures, n_half;
    catch e
        printf "[startup] no state file found for n_half=%o, starting fresh.\n", n_half;
    end try;

    bounds := GetBoundsTable(Q_VAL);
    global_bounds := AssociativeArray();
    global_bounds[Q_VAL] := bounds;
    function SymplecticDual(C)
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

    function BuildCode(Fq_b, n, words)
        valid_words := [];
        for w in words do
            seq := Eltseq(w);
            is_zero := true;
            for x in seq do if x ne 0 then is_zero := false; break; end if; end for;
            if not is_zero then Append(~valid_words, seq); end if;
        end for;
        if #valid_words eq 0 then return LinearCode(ZeroMatrix(Fq_b, 1, n)); end if;
        return LinearCode(Matrix(Fq_b, valid_words));
    end function;

    // --------------------------------------------------------------------
    // Main Loop
    // --------------------------------------------------------------------
    PrintFile(output_path, "========================================================================");
    PrintFile(output_path, Sprintf("NEW SESSION  target_d=%o", TARGET_D));
    PrintFile(output_path, "========================================================================");

    hits := 0;

    if n_half gt 40 then MAX_TRIALS := 100; end if;
    logged_field_roots := false;
    logged_reconstruction_roots := false;

    for trial in [1..MAX_TRIALS] do

        // n_half := &+m_list;
        n_full := 2 * n_half;
        full_m := m_list cat m_list;
        full_lam := lambda_list cat [ l^(-1) : l in lambda_list ];
        
        msg := Sprintf("\n[Trial %o] M=%o λ=%o n_full=%o", trial, m_list, lambda_list, n_full);
        print msg; PrintFile(output_path, msg);
        log_field_roots_this_trial := not logged_field_roots;
        
        // 2. Build Constituents
        scr, cr, cr_pairs, fac, eps, F_scr, F_cr_pair, F_cr := FactoriseAndBuildFields(
            full_m,
            full_lam,
            Q_VAL :
            RootLogPath := log_field_roots_this_trial select output_path else "",
            PrintRoots := log_field_roots_this_trial
        );
        logged_field_roots := true;
        C_scr, C_cr := MakeConstituents(scr, cr_pairs, eps, F_scr, F_cr, Q_VAL, m_list, lambda_list);
        
        // 3. Deduplication via Component Code Echelon Forms
        // ----------------------------------------------------------------
        // We extract the matrices from the associative arrays, sort them by 
        // their polynomial keys to ensure a deterministic order, and hash their RRE forms.
        
        function BuildComponentSignature(C_dict)
            sig := "";
            keys := Sort([ k : k in Keys(C_dict) ]); // Sort polynomials to guarantee order
            for k in keys do
                M := Matrix(C_dict[k]);          // Convert sequence of sequences to Matrix
                E := EchelonForm(M);             // Get the canonical Reduced Row Echelon form
                sig *:= Sprintf("[%o:%o]", k, E); // Concatenate to the signature string
            end for;
            return sig;
        end function;

        sig_scr := BuildComponentSignature(C_scr);
        sig_cr  := BuildComponentSignature(C_cr);
        
        sig_str := Sprintf("%o|%o|SCR:%o|CR:%o", m_list, lambda_list, sig_scr, sig_cr);
        
        if sig_str in seen_signatures then
            msg := "  -> duplicate component codes (seen before)";
            print msg; PrintFile(output_path, msg);
            continue;
        end if;
        
        Include(~seen_signatures, sig_str);
        PrintFile(state_file, sig_str); // Append to state file
        // ----------------------------------------------------------------

        // 4. Reconstruct Code
        C_w_dict := AssociativeArray();
        for k in Keys(C_scr) do C_w_dict[k] := C_scr[k]; end for;
        for k in Keys(C_cr) do C_w_dict[k] := C_cr[k]; end for;
        
        F_fields := AssociativeArray();
        for f in scr do F_fields[f] := F_scr[f]; end for;
        for f in cr do F_fields[f] := F_cr[f]; end for;
        
        log_reconstruction_roots_this_trial := not logged_reconstruction_roots;
        words := ReconstructMTCode(
            Q_VAL,
            full_m,
            fac,
            C_w_dict,
            F_fields :
            RootLogPath := log_reconstruction_roots_this_trial select output_path else "",
            PrintRoots := log_reconstruction_roots_this_trial
        );
        logged_reconstruction_roots := true;
        C := BuildCode(Fq, n_full, words);
        if Dimension(C) eq 0 then
            msg := "  -> reconstructed code is empty";
            print msg; PrintFile(output_path, msg);
            continue;
        end if;
        
        // 5. Duals and Bounds
        C_perp_s := SymplecticDual(C);
        C_sum := C + C_perp_s; // Native linear sum
        
        qinfo := ComputeQuantumBounds(C, C_perp_s, C_sum, TARGET_D, Q_VAL, global_bounds);

        code_type := qinfo[1]; self_orth := qinfo[2]; two_e := qinfo[3]; e := qinfo[4]; 
        dc := qinfo[5]; d_perp := qinfo[6]; d_sum := qinfo[7]; dq_lb := qinfo[8]; lo := qinfo[9]; 
        hi := qinfo[10]; nq := qinfo[11]; kq := qinfo[12]; dq_e := qinfo[13]; 
        achiev := qinfo[14]; skip_reason := qinfo[15];

        if skip_reason ne "None" then
            msg := Sprintf("  -> filtered (%o)", skip_reason);
            print msg; PrintFile(output_path, msg);
            continue;
        end if;
        
        // 6. Logging
        msg1 := Sprintf("  C      : [%o, %o, %o]", n_full, Dimension(C), dc ne -1 select dc else "?");
        msg2 := Sprintf("  C^⊥S   : [%o, %o, %o]", n_full, Dimension(C_perp_s), d_perp ne -1 select d_perp else "?");
        msg3 := Sprintf("  C+C^⊥S : [%o, %o, %o]", n_full, Dimension(C_sum), d_sum ne -1 select d_sum else "?");
        msg4 := Sprintf("  Q(C)   : [[%o, %o, %o]]", nq, kq, dq_lb ne -1 select dq_e else "?");
        msg5 := Sprintf("  dq_lb = min(%o, %o +1) = %o", d_perp, d_sum, dq_lb);
        
        print msg1; PrintFile(output_path, msg1);
        print msg2; PrintFile(output_path, msg2);
        print msg3; PrintFile(output_path, msg3);
        print msg4; PrintFile(output_path, msg4);
        print msg4; PrintFile(output_path, msg5);
        
        if achiev ne "None" then
            hits +:= 1;
            hit_msg := Sprintf("  *** HIT #%o this session ***", hits);
            print hit_msg; PrintFile(output_path, hit_msg);
            
            PrintFile(mt_codes_path, "========================================================================");
            PrintFile(mt_codes_path, Sprintf("Trial %o (%o) M=%o λ=%o", trial, code_type, m_list, lambda_list));
            PrintFile(mt_codes_path, msg1); PrintFile(mt_codes_path, msg2); PrintFile(mt_codes_path, msg3);
            PrintFile(mt_codes_path, Sprintf("2e = %o\ne = %o", two_e, e));
            PrintFile(mt_codes_path, msg4); PrintFile(mt_codes_path, msg5);
            PrintFile(mt_codes_path, Sprintf("Achievability: %o\n", achiev));
            PrintFile(mt_codes_path, "Generator Matrix:");
            // PrintFile(mt_codes_path, Sprintf("%o", BasisMatrix(C)));
            // 1. Print Overall Generator Matrix
            PrintFile(mt_codes_path, "\n--- Overall Generator Matrix (C) ---");
            PrintFile(mt_codes_path, Sprintf("%o", BasisMatrix(C)));
            
            // 2. Print SCR Components
            if #scr gt 0 then
                PrintFile(mt_codes_path, "\n--- SR Component Matrices ---");
                for f in scr do
                    PrintFile(mt_codes_path, Sprintf("Polynomial: %o", f));
                    PrintFile(mt_codes_path, Sprintf("%o\n", Matrix(C_scr[f])));
                end for;
            end if;

            // 3. Print CR Components
            if #cr gt 0 then
                PrintFile(mt_codes_path, "--- RP Component Matrices ---");
                for p in cr do
                    PrintFile(mt_codes_path, Sprintf("Polynomial: %o", p));
                    PrintFile(mt_codes_path, Sprintf("%o\n", Matrix(C_cr[p])));
                end for;
            end if;
            PrintFile(mt_codes_path, "\n");

            ExportTrialToCSV(csv_path, trial, m_list, lambda_list, Q_VAL, n_half, 
            Dimension(C), Dimension(C_sum), qinfo, BasisMatrix(C), scr, cr, C_scr, C_cr);
        end if;
        
        ExportTrialToCSV(csv_path_ga, trial, m_list, lambda_list, Q_VAL, n_half, 
            Dimension(C), Dimension(C_sum), qinfo, BasisMatrix(C), scr, cr, C_scr, C_cr);

    end for;

    print "========================================================================";
    printf "SESSION END  hits=%o\n", hits;
    print "========================================================================";
end for;
