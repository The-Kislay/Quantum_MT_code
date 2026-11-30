// ====================================================================
// param_search.m
// Search for good (M_LIST, LAMBDA_LIST) candidates for 3-block MT codes over GF(3).
//
// Filter criteria applied to every irreducible factor f in the combined factorisation:
//    k_f = sum(eps[f][1 .. ell]) >= MIN_K_F (default 2)
//    This ensures dim(G_w) = 2*k_f >= 4 > 3 for every constituent.
//
// Constraints:
//    gcd(mi, q=3) = 1  (mi must not be divisible by 3)
//    m1 + m2 + m3 <= SUM_MAX (default 50)
// ====================================================================

load "factor_field_vs.m";

// --------------------------------------------------------------------
// User Configuration
// --------------------------------------------------------------------
Q := 5;
ELL := 3;
M_MAX := 60;
SUM_MAX := 60;
SUM_MIN := 11;
MIN_K_F := 2;

System("mkdir -p results");
out_path := "results/param_candidates_q_5.txt";

// --------------------------------------------------------------------
// Core checker function
// --------------------------------------------------------------------
// function CheckCandidate(m_list, lambda_list, q, min_k_f)
//     ell := #m_list;
//     full_m := m_list cat m_list;
//     Fq := GF(q);
    
//     // In GF(3), the inverse of 1 is 1, and the inverse of 2 is 2. 
//     // This perfectly matches your main1.m lambda concatenation format.
//     full_lam := lambda_list cat [ IntegerRing()!(Fq!l)^(-1) : l in lambda_list ];

//     scr, cr, cr_pairs, fac, eps, _, _, _ := FactoriseAndBuildFields(full_m, full_lam, q);

//     passes := true;
//     factor_rows := [];

//     for f in fac do
//         // Extract the first 'ell' elements of eps[f] to check active half-blocks
//         eps_half := [ eps[f][i] : i in [1..ell] ];
//         k_f := &+ eps_half;
        
//         Append(~factor_rows, <Sprint(f), Degree(f), k_f, eps_half>);
        
//         if k_f lt min_k_f then
//             passes := false;
//         end if;
//     end for;

//     n_half := &+ m_list;
    
//     // Format into strings to match the Python dictionary output structure
//     scr_str := [ Sprint(f) : f in scr ];
//     cr_pairs_str := [ [Sprint(p[1]), Sprint(p[2])] : p in cr_pairs ];
    
//     info := <n_half, scr_str, cr_pairs_str, factor_rows>;
    
//     return passes, info;
// end function;
Fq := GF(Q);

// --------------------------------------------------------------------
// FAST Core checker function (No Field Building!)
// --------------------------------------------------------------------
function CheckCandidateFast(m_list, lambda_list, q, min_k_f)
    ell := #m_list;
    P<x> := PolynomialRing(Fq); // Native Magma polynomial ring
    
    full_m := m_list cat m_list;
    // full_lam := lambda_list cat [ IntegerRing()!(Fq!l)^(-1) : l in lambda_list ];
    full_lam := [ Fq!l : l in lambda_list ] cat [ (Fq!l)^(-1) : l in lambda_list ];

    eps := AssociativeArray();
    
    // Natively factorize the polynomials
    for i in [1..2*ell] do
        m := full_m[i];
        lam := Fq ! full_lam[i];
        
        facs := Factorization(x^m - lam);
        for fp in facs do
            f := fp[1];
            mult := fp[2];
            if not IsDefined(eps, f) then
                eps[f] := [0 : _ in [1..2*ell]];
            end if;
            eps[f][i] := mult;
        end for;
    end for;

    passes := true;
    factor_rows := [];
    
    for f in Keys(eps) do
        eps_half := [ eps[f][i] : i in [1..ell] ];
        k_f := &+ eps_half;
        
        Append(~factor_rows, <Sprint(f), Degree(f), k_f, eps_half>);
        
        if k_f lt min_k_f then
            passes := false;
        end if;
    end for;

    n_half := &+ m_list;
    
    // We skip calculating SCR/CR exactly here to save pure speed. 
    // The main script will handle the exact field algebra later.
    info := <n_half, ["Computed in main script"], [], factor_rows>;
    
    return passes, info;
end function;

// --------------------------------------------------------------------
// Main Search Loop (With Progress Tracking)
// --------------------------------------------------------------------
valid_m := [ m : m in [1..M_MAX] | Gcd(m, Q) eq 1 ];

printf "Q=%o  ell=%o  m_max=%o  sum_min=%o  sum_max=%o  min_k_f=%o\n", Q, ELL, M_MAX, SUM_MIN, SUM_MAX, MIN_K_F;
printf "Valid m values (%o total): %o\n\n", #valid_m, valid_m;

candidates := [* *];
total_checked := 0;
//lambda_pool generation to collect list of lambda_i's vali for MT code
// lam_pool := [[1,1,2],[1,2,1],[2,1,1],[2,2,1],[2,1,2],[1,2,2]];
elts := [ a : a in Fq | a ne 0 ];
lam_pool := [];
for a in elts do
  for b in elts do
    for c in elts do
      if not (a eq b and b eq c) then
        Append(~lam_pool, [a, b, c]);
      end if;
    end for;
  end for;
end for;
printf "lam_pool size: %o\n", #lam_pool;
//-------------------------

for i1 in [1..#valid_m] do
    m1 := valid_m[i1];
    for i2 in [i1..#valid_m] do
        m2 := valid_m[i2];
        if m2 eq m1 then continue; end if;
        for i3 in [i2..#valid_m] do
            m3 := valid_m[i3];
            
            m_list := [m1, m2, m3];
            sum_m := m1 + m2 + m3;
            
            if sum_m lt SUM_MIN or sum_m gt SUM_MAX then continue; end if;

            for j in [1..#lam_pool] do
                
                lambda_list := lam_pool[j];
                total_checked +:= 1;

                // PROGRESS TRACKER: Prints every 5,000 iterations
                if total_checked mod 5000 eq 0 then
                    printf "  ... checked %o combinations ...\n", total_checked;
                end if;

                passes, info := CheckCandidateFast(m_list, lambda_list, Q, MIN_K_F);
                if passes then
                    Append(~candidates, <m_list, lambda_list, info>);
                end if;

            end for;
            
        end for;
    end for;
end for;

printf "\n[DONE] Checked %o combinations total.\n", total_checked;
printf "Qualifying pairs: %o\n\n", #candidates;

// // --------------------------------------------------------------------
// // Main Search Loop
// // --------------------------------------------------------------------
// valid_m := [ m : m in [1..M_MAX] | Gcd(m, Q) eq 1 ];

// printf "Q=%o  ell=%o  m_max=%o  sum_min=%o  sum_max=%o  min_k_f=%o\n", Q, ELL, M_MAX, SUM_MIN, SUM_MAX, MIN_K_F;
// printf "Valid m values (%o total): %o\n\n", #valid_m, valid_m;

// candidates := [* *];
// total_checked := 0;

// // Enumerate combinations with replacement (m1 <= m2 <= m3)
// for i1 in [1..#valid_m] do
//     m1 := valid_m[i1];
//     for i2 in [i1..#valid_m] do
//         m2 := valid_m[i2];
//         for i3 in [i2..#valid_m] do
//             m3 := valid_m[i3];
            
//             m_list := [m1, m2, m3];
//             sum_m := m1 + m2 + m3;
            
//             if sum_m lt SUM_MIN or sum_m gt SUM_MAX then continue; end if;

//             // Enumerate Cartesian product of lambdas
//             for lam1 in [1, 2] do
//                 for lam2 in [1, 2] do
//                     for lam3 in [1, 2] do
//                         lambda_list := [lam1, lam2, lam3];
//                         total_checked +:= 1;

//                         passes, info := CheckCandidate(m_list, lambda_list, Q, MIN_K_F);
//                         if passes then
//                             Append(~candidates, <m_list, lambda_list, info>);
//                         end if;
//                     end for;
//                 end for;
//             end for;
            
//         end for;
//     end for;
// end for;

// printf "Checked %o combinations\n", total_checked;
// printf "Qualifying pairs: %o\n\n", #candidates;

// --------------------------------------------------------------------
// Console Output Table
// --------------------------------------------------------------------
hdr := Sprintf("%-22o %-12o %-7o %-6o %-4o %o", "M_LIST", "λ", "n_half", "#fac", "SCR", "CR_pairs");
print hdr;
print "--------------------------------------------------------------------";
for cand in candidates do
    m_list := cand[1];
    lam := cand[2];
    info := cand[3];
    
    printf "%-22o %-12o %-7o %-6o %-4o %o\n", 
           Sprint(m_list), Sprint(lam), info[1], #info[4], #info[2], #info[3];
end for;

// --------------------------------------------------------------------
// Save to File
// --------------------------------------------------------------------
// Start a fresh file
Write(out_path, "3-block MT parameter candidates" : Overwrite := true);
Write(out_path, Sprintf("q=%o  ell=%o  m_max=%o  sum_max=%o  min_k_f=%o", Q, ELL, M_MAX, SUM_MAX, MIN_K_F));
Write(out_path, "================================================================================");

for cand in candidates do
    m_list := cand[1]; lam := cand[2]; info := cand[3];
    n_half := info[1]; scr := info[2]; cr_pairs := info[3]; factor_rows := info[4];

    Write(out_path, Sprintf("\nM_LIST=%o  LAMBDA_LIST=%o  n_half=%o", m_list, lam, n_half));
    Write(out_path, Sprintf("  SCR factors : %o", scr));
    Write(out_path, Sprintf("  CR pairs    : %o", cr_pairs));
    Write(out_path, Sprintf("  %-35o %-5o %-5o %o", "Factor", "deg", "k_f", "eps_half"));
    for r in factor_rows do
        Write(out_path, Sprintf("  %-35o %-5o %-5o %o", r[1], r[2], r[3], Sprint(r[4])));
    end for;
end for;

// Deduplicate M_LISTs
unique_m := {};
for cand in candidates do Include(~unique_m, cand[1]); end for;
unique_m_seq := Sort(Setseq(unique_m));

Write(out_path, "\n================================================================================");
Write(out_path, Sprintf("Unique M_LISTs (%o total, for at least one lambda):", #unique_m_seq));

for mt in unique_m_seq do
    lams := [ cand[2] : cand in candidates | cand[1] eq mt ];
    Write(out_path, Sprintf("  %-25o  qualifying lambdas: %o", Sprint(mt), Sprint(lams)));
end for;

printf "\nSaved: %o\n", out_path;

printf "\nUnique M_LISTs that qualify (%o):\n", #unique_m_seq;
for mt in unique_m_seq do
    printf "  %o\n", Sprint(mt);
end for;