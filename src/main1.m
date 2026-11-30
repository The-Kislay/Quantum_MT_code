// ====================================================================
// main1.m - Execution Engine and Infinite Search Loop
// ====================================================================

load "search_math.m";
SetColumns(0); // <--- ADD THIS LINE TO DISABLE AUTO-WRAPPING

// --------------------------------------------------------------------
// User Configuration
// --------------------------------------------------------------------
Q_VAL := 3;
M_POOL := [11, 13, 14, 16, 17, 19, 20, 22, 23, 25];
LAMBDA_POOL := [1, 2];
M_LIST_LENGTH := 1;
TARGET_D := 10;
MAX_TRIALS := 10; // Magma doesn't handle Ctrl+C gracefully in loops, so we bound it

// ====================================================================
// Dynamic File Saving (Using Random Seed to prevent overwriting)
// ====================================================================
run_id := GetSeed(); // Grabs the unique random seed of this specific run

// 1. Create the run-specific directory FIRST!
System(Sprintf("mkdir -p results/search/%o/", run_id));

// 2. Assign the dynamic paths using the seed
mt_codes_path := Sprintf("results/search/%o/mt_codes_%o.txt", run_id, run_id);
output_path   := Sprintf("results/search/%o/output_%o.txt", run_id, run_id);
csv_path := Sprintf("results/search/%o/data_%o.csv", run_id, run_id);

// ---> ADD THIS LINE <---
// Initialize the CSV file with the header immediately so it only prints once.
PrintFile(csv_path, "Trial,Q,M_List,Lambda_List,n,k,d,n_perp,k_perp,d_perp,CodeType,SelfOrth_C,SelfOrth_Dual,TwoE,E_Perp,nq,kq,dq_lb,nq_perp,kq_perp,dq_lb_perp,Achiev,Achiev_Perp,SCR,CR,G_Matrix,C_scr,C_cr");

printf "[startup] Outputs will be safely saved to:\n  -> %o\n  -> %o\n", mt_codes_path, output_path;
// ====================================================================

state_file := Sprintf("results/search/seen_q%o_len%o.txt", Q_VAL, M_LIST_LENGTH);

bounds := GetBoundsTable(Q_VAL);
global_bounds := AssociativeArray();
global_bounds[Q_VAL] := bounds;
Fq := GF(Q_VAL);

// --------------------------------------------------------------------
// Persistence / Deduplication
// --------------------------------------------------------------------
seen_signatures := {};

// Load previous state if it exists
try
    state_str := Read(state_file);
    lines := Split(state_str, "\n");
    for line in lines do Include(~seen_signatures, line); end for;
    printf "[startup] loaded %o prior signatures.\n", #seen_signatures;
catch e
    printf "[startup] no state file found, starting fresh.\n";
end try;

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

for trial in [1..MAX_TRIALS] do
    // 1. Sample Params
    m_list := [5, 10, 10]; //[ Random(M_POOL) : _ in [1..M_LIST_LENGTH] ];
    lambda_list := [2, 1, 1]; //[ Random(LAMBDA_POOL) : _ in [1..M_LIST_LENGTH] ];
    
    n_half := &+m_list;
    n_full := 2 * n_half;
    full_m := m_list cat m_list;
    full_lam := lambda_list cat [ IntegerRing()!(Fq!l)^(-1) : l in lambda_list ];
    
    msg := Sprintf("\n[Trial %o] M=%o λ=%o n_full=%o", trial, m_list, lambda_list, n_full);
    print msg; PrintFile(output_path, msg);
    
    // 2. Build Constituents
    scr, cr, cr_pairs, fac, eps, F_scr, F_cr_pair, F_cr := FactoriseAndBuildFields(full_m, full_lam, Q_VAL);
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
    
    words := ReconstructMTCode(Q_VAL, full_m, fac, C_w_dict, F_fields);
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

    code_type := qinfo[1]; self_orth := qinfo[2]; two_e := qinfo[3]; e_perp := qinfo[4]; 
    dc := qinfo[5]; d_perp := qinfo[6]; d_sum := qinfo[7]; dq_lb := qinfo[8]; dq_lb_perp := qinfo[9]; 
    nq := qinfo[10]; kq := qinfo[11]; nq_perp := qinfo[12]; kq_perp := qinfo[13]; 
    skip_reason := qinfo[14]; achiev := qinfo[15]; achiev_perp := qinfo[16];

    if skip_reason ne "None" then
        msg := Sprintf("  -> filtered (%o)", skip_reason);
        print msg; PrintFile(output_path, msg);
        continue;
    end if;
    
    // 6. Logging
    msg1 := Sprintf("  C      : [%o, %o, %o]", n_full, Dimension(C), dc ne -1 select dc else "?");
    msg2 := Sprintf("  C^⊥S   : [%o, %o, %o]", n_full, Dimension(C_perp_s), d_perp ne -1 select d_perp else "?");
    msg3 := Sprintf("  C+C^⊥S : [%o, %o, %o]", n_full, Dimension(C_sum), d_sum ne -1 select d_sum else "?");
    msg4 := Sprintf("  Q(C)   : [[%o, %o, %o]]", nq, kq, dq_lb ne -1 select dq_lb else "?");
    msg5 := Sprintf("  Q(C^⊥S): [[%o, %o, %o]]", nq_perp, kq_perp, dq_lb_perp ne -1 select dq_lb_perp else "?");
    
    print msg1; PrintFile(output_path, msg1);
    print msg2; PrintFile(output_path, msg2);
    print msg3; PrintFile(output_path, msg3);
    print msg4; PrintFile(output_path, msg4);
    print msg5; PrintFile(output_path, msg5);
    
    if achiev ne "None" or achiev_perp ne "None" then
        hits +:= 1;
        hit_msg := Sprintf("  *** HIT #%o this session ***", hits);
        print hit_msg; PrintFile(output_path, hit_msg);
        
        PrintFile(mt_codes_path, "========================================================================");
        PrintFile(mt_codes_path, Sprintf("Trial %o (%o) M=%o λ=%o", trial, code_type, m_list, lambda_list));
        PrintFile(mt_codes_path, msg1); PrintFile(mt_codes_path, msg2); PrintFile(mt_codes_path, msg3);
        PrintFile(mt_codes_path, Sprintf("2e = %o\n2e_perp = %o", two_e, 2*e_perp));
        PrintFile(mt_codes_path, msg4); PrintFile(mt_codes_path, msg5);
        PrintFile(mt_codes_path, Sprintf("Achievability: %o\nAchievability Perp: %o", achiev, achiev_perp));
        PrintFile(mt_codes_path, "Generator Matrix:");
        // PrintFile(mt_codes_path, Sprintf("%o", BasisMatrix(C)));
        // 1. Print Overall Generator Matrix
        PrintFile(mt_codes_path, "\n--- Overall Generator Matrix (C) ---");
        PrintFile(mt_codes_path, Sprintf("%o", BasisMatrix(C)));
        
        // 2. Print SCR Components
        if #scr gt 0 then
            PrintFile(mt_codes_path, "\n--- SCR Component Matrices ---");
            for f in scr do
                PrintFile(mt_codes_path, Sprintf("Polynomial: %o", f));
                PrintFile(mt_codes_path, Sprintf("%o\n", Matrix(C_scr[f])));
            end for;
        end if;

        // 3. Print CR Components
        if #cr gt 0 then
            PrintFile(mt_codes_path, "--- CR Component Matrices ---");
            for p in cr do
                PrintFile(mt_codes_path, Sprintf("Polynomial: %o", p));
                PrintFile(mt_codes_path, Sprintf("%o\n", Matrix(C_cr[p])));
            end for;
        end if;
        PrintFile(mt_codes_path, "\n");
    end if;
        
    // // ... excel friendly csv...
    // if achiev ne "None" or achiev_perp ne "None" then
    //     csvinfo := <n_half, Dimension(C), dc, n_half, Dimension(C_perp_s), d_perp, C_perp_s subset SymplecticDual(C_perp_s) >;
    //     ExportTrialToCSV(csv_path, trial, m_list, lambda_list, Q_VAL, csvinfo, qinfo, BasisMatrix(C));
    // end if;

    // --- EXPORT TO CSV ---
    // Because this is AFTER the 'continue' skip check, it will only log 
    // codes that were fully evaluated and have real distances.
    csvinfo := <n_half, Dimension(C), dc, n_half, Dimension(C_perp_s), d_perp, C_perp_s subset SymplecticDual(C_perp_s) >;
    
    ExportTrialToCSV(csv_path, trial, m_list, lambda_list, Q_VAL, csvinfo, qinfo, BasisMatrix(C), scr, cr, C_scr, C_cr);

end for;

print "========================================================================";
printf "SESSION END  hits=%o\n", hits;
print "========================================================================";