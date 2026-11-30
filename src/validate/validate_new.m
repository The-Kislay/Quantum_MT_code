// ====================================================================
// MT Quantum Code Verification and Parameter Computation
// ====================================================================

// [OPTIONAL] Uncomment the line below to save the output directly to a text file
SetOutputFile("Quantum_Code_Appendix_Proof.txt");

// 1. Load your existing math functions
load "search_math.m";

printf "====================================================================\n";
printf "          NEW QUANTUM CODE VERIFICATION & PARAMETER REPORT          \n";
printf "====================================================================\n\n";

// --------------------------------------------------------------------
// Inputs (Replace these with your actual lists and field)
// --------------------------------------------------------------------
F := GF(3); // Base field (e.g., GF(3) for q=3)

M_list := [1,16,16,1,16,16]; // Example block lengths
lambda_list := [F!2, F!1, F!1, F!2, F!1, F!1]; // Example twist constants (must be cast to F)

printf "--- 1. Initialization Parameters ---\n";
printf "Base Field (F):                %o\n", F;
printf "Block Lengths (M_list):        %o\n", M_list;
printf "Twist Constants (lambda_list): %o\n\n", lambda_list;


row_list := [
    //1
    [1, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 2, 2, 0, 2, 2, 1, 2, 0, 0, 0, 0, 1, 2, 2, 0, 2, 2, 1, 0, 1, 1, 0, 2, 0, 0, 0, 1, 1, 1, 0, 2, 1, 2, 0, 0, 0, 2, 2, 2, 2],
    //2
    [0, 1, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 2, 2, 0, 0, 0, 0, 0, 0, 0, 0, 0, 2, 0, 1, 0, 0, 1, 0, 0, 0, 0, 2, 0, 1, 2, 2, 2, 1, 1, 0, 1, 0, 2, 0, 2, 0, 0, 1, 0, 0, 1, 1, 1, 2, 0, 2, 1, 1, 0, 2, 1],
    //3
    [0, 0, 1, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 2, 1, 0, 0, 0, 0, 0, 0, 0, 0, 0, 2, 2, 1, 1, 0, 1, 1, 0, 0, 0, 0, 0, 0, 0, 0, 0, 1, 2, 2, 2, 0, 2, 1, 1, 0, 0, 0, 0, 1, 1, 0, 0, 2, 2, 1, 2, 0, 1, 0, 1],
    //4
    [0, 0, 0, 1, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 1, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 2, 2, 1, 0, 0, 0, 0, 0, 0, 2, 1, 1, 2, 0, 2, 1, 2, 2, 2, 2, 0, 0, 0, 2, 2, 1, 2, 2, 1, 1, 0, 0, 0, 1, 0, 0],
    //5
    [0, 0, 0, 0, 1, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 1, 0, 0, 0, 0, 0, 0, 0, 0, 0, 2, 1, 2, 2, 1, 2, 2, 0, 0, 0, 1, 2, 2, 1, 0, 2, 0, 2, 2, 1, 2, 0, 0, 0, 0, 0, 2, 0, 0, 0, 2, 1, 0, 0, 2, 1, 1, 1, 1, 0],
    //6
    [0, 0, 0, 0, 0, 1, 0, 0, 0, 0, 0, 0, 0, 0, 0, 1, 1, 0, 0, 0, 0, 0, 0, 0, 0, 0, 2, 1, 1, 0, 1, 0, 2, 0, 0, 0, 1, 0, 1, 2, 0, 2, 0, 2, 1, 0, 2, 2, 1, 2, 0, 0, 0, 2, 2, 1, 1, 2, 1, 1, 0, 0, 2, 0, 2, 0],
    //7
    [0, 0, 0, 0, 0, 0, 1, 0, 0, 0, 0, 0, 0, 0, 0, 1, 2, 0, 0, 0, 0, 0, 0, 0, 0, 0, 2, 1, 1, 2, 2, 0, 0, 0, 0, 0, 2, 1, 1, 1, 0, 1, 1, 2, 2, 0, 0, 2, 2, 2, 0, 0, 0, 0, 1, 0, 2, 1, 2, 2, 1, 1, 1, 1, 1, 1],
    //8
    [0, 0, 0, 0, 0, 0, 0, 1, 0, 0, 0, 0, 0, 0, 0, 2, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 2, 2, 2, 1, 2, 0, 0, 0, 0, 0, 0, 0, 1, 0, 2, 1, 0, 2, 0, 1, 2, 2, 1, 0, 0, 0, 0, 2, 1, 2, 2, 1, 2, 2, 0, 1, 0, 1, 1, 0],
    //9
    [0, 0, 0, 0, 0, 0, 0, 0, 1, 0, 0, 0, 0, 0, 0, 0, 2, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 2, 2, 2, 1, 2, 0, 0, 0, 0, 0, 0, 0, 1, 0, 2, 1, 0, 2, 0, 1, 2, 2, 1, 0, 0, 0, 0, 2, 1, 2, 2, 1, 2, 2, 0, 1, 0, 1, 1],
    //10
    [0, 0, 0, 0, 0, 0, 0, 0, 0, 1, 0, 0, 0, 0, 0, 2, 2, 0, 0, 0, 0, 0, 0, 0, 0, 0, 2, 0, 0, 2, 2, 2, 2, 0, 0, 0, 1, 2, 2, 2, 1, 0, 2, 2, 2, 2, 1, 0, 0, 2, 0, 0, 0, 2, 1, 0, 0, 1, 0, 1, 0, 2, 2, 1, 0, 0],
    //11
    [0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 1, 0, 0, 0, 0, 2, 1, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 1, 2, 1, 1, 0, 2, 0, 0, 0, 0, 1, 2, 0, 1, 0, 1, 0, 2, 0, 2, 2, 0, 2, 0, 0, 2, 0, 1, 1, 0, 2, 2, 1, 2, 0, 2, 1, 0, 1],
    //12
    [0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 1, 0, 0, 0, 1, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 2, 2, 1, 0, 0, 0, 0, 0, 0, 0, 2, 0, 2, 2, 1, 2, 2, 0, 0, 1, 0, 2, 2, 1, 0, 0, 2, 1, 0, 2, 0, 1, 1, 0, 0, 2, 2, 1, 0, 0]
    ];
rlst := [
    //13
    ["0 0 0 0 0 0 0 0 0 0 0 0 1 0 0 0 1 0 0 0 0 0 0 0 0 0 0 2 2 1 0 0 0 0 0 0 2 1 1 2 0 2 1 2 2 2 2 0 0 0 0 0 0 2 1 0 2 0 1 1 0 0 2 2 1 0"],
    //14
    ["0 0 0 0 0 0 0 0 0 0 0 0 0 1 0 1 1 0 0 0 0 0 0 0 0 0 1 0 1 2 1 2 0 0 0 0 1 2 0 2 0 1 1 0 2 1 2 0 0 1 0 0 2 0 2 0 2 1 1 1 2 2 2 2 0 0"],
    //15
    ["0 0 0 0 0 0 0 0 0 0 0 0 0 0 1 1 2 0 0 0 0 0 0 0 0 0 1 1 2 1 2 0 2 0 0 0 0 0 2 1 1 2 2 0 2 0 2 0 1 2 0 0 2 2 0 1 2 1 2 1 2 1 1 2 0 2"],
    //16
    ["0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 1 0 0 0 0 0 0 0 0 1 2 1 1 2 0 0 0 0 0 0 2 0 2 1 1 2 0 2 2 1 2 1 1 0 0 1 0 2 2 2 1 2 1 2 2 2 2 0 0"],
    //17
    ["0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 1 0 0 0 0 0 0 0 0 1 2 1 1 2 0 0 0 0 2 2 0 0 0 2 0 2 2 1 0 1 0 2 0 0 0 1 0 2 2 2 1 2 1 2 2 2 2 0"],
    //18
    ["0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 1 0 0 0 0 0 0 0 0 1 2 1 1 2 0 0 0 1 0 1 0 2 2 0 0 0 0 0 0 0 2 0 0 0 0 1 0 2 2 2 1 2 1 2 2 2 2"],
    //19
    ["0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 1 0 0 0 0 0 1 2 1 2 1 1 1 0 0 0 1 1 2 0 0 2 2 0 0 0 0 2 0 0 0 0 2 1 1 0 1 2 2 0 1 2 2 1 1 1"],
    //20
    ["0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 1 0 0 0 0 2 2 1 0 0 1 1 0 0 0 0 2 1 0 2 2 0 2 1 1 2 1 1 2 0 0 1 1 0 2 2 1 2 1 0 1 1 0 2 2"],
    //21
    ["0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 1 0 0 0 2 0 1 0 1 0 1 0 0 0 1 2 1 2 1 0 1 0 1 0 2 0 2 2 0 0 0 2 1 1 2 0 0 1 0 2 1 2 2 1"],
    //22
    ["0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 1 0 0 2 0 2 0 1 1 0 0 0 0 1 0 1 2 0 2 2 1 2 0 1 0 1 0 0 0 1 2 1 2 0 2 0 2 1 0 1 2 0 0"],
    //23
    ["0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 1 0 0 2 0 2 0 1 1 0 0 0 0 1 0 1 2 0 2 2 1 2 0 1 0 1 0 0 0 1 2 1 2 0 2 0 2 1 0 1 2 0"],
    //24
    ["0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 1 2 1 1 2 0 0 1 0 0 0 2 0 2 1 1 2 0 2 2 1 2 1 1 0 0 0 2 0 2 0 2 1 1 1 1 0 2 1 1 2"],
    //25
    ["0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 1 0 0 2 0 1 2 2 2 0 0 2 0 1 2 2 2 0 0 1 0 2 1 1 1 0 0 1 0 2 1 1 1"],
    //26
    ["0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 1 0 1 1 2 0 2 2 1 0 1 1 2 0 2 2 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0"],
    //27
    ["0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 1 1 2 0 2 2 1 0 1 1 2 0 2 2 1 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0"],
    //28
    ["0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 1 0 1 1 2 0 2 2 1 0 1 1 2 0 2 2"],
    //29
    ["0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 1 1 2 0 2 2 1 0 1 1 2 0 2 2 1"]
];

lst := [];

for m in rlst do 
    str := m[1];
        
    // Create a temporary list for just this single row
    single_row := [ StringToInteger(x) : x in Split(str, " ") ];
        
    Append(~row_list, single_row);
end for;


// --------------------------------------------------------------------
// MT Verification Function
// --------------------------------------------------------------------
function MTShift(v, M_list, lambda_list)
    F_base := Parent(v[1]);
    shifted_seq := [];
    idx := 1;
    for i in [1..#M_list] do
        m := M_list[i];
        lam := F_base ! lambda_list[i];
        
        // Extract the current block
        block := [ v[idx + j] : j in [0..m-1] ];
        
        // Apply the lambda-constacyclic right shift
        shifted_block := [ lam * block[m] ] cat [ block[j] : j in [1..m-1] ];
        
        shifted_seq cat:= shifted_block;
        idx +:= m;
    end for;
    return Vector(F_base, shifted_seq);
end function;

// --------------------------------------------------------------------
// Main Execution
// --------------------------------------------------------------------

// 2. Generate the classical code C
G := Matrix(F, row_list);
C := LinearCode(G);
n := Length(C);
k := Dimension(C);

printf "--- 2. Generator Matrix (G) ---\n";
print G; 
printf "\n";

printf "--- 3. Classical Code (C) Properties ---\n";
printf "Length (n):    %o\n", n;
printf "Dimension (k): %o\n\n", k;

// 3. Verify if C is an MT code
is_MT := true;
for i in [1..Nrows(G)] do
    v := G[i];
    v_shifted := MTShift(v, M_list, lambda_list);
    if not (v_shifted in C) then
        is_MT := false;
        break;
    end if;
end for;

printf "--- 4. Multi-Twisted (MT) Code Verification for C ---\n";
if is_MT then
    printf "[+] VERIFIED: The code C IS a valid Lambda-MT code.\n\n";
else
    printf "[-] FAILED: The code C is NOT a Lambda-MT code for the given M_list and lambda_list.\n\n";
end if;

// 4. Compute Symplectic Dual & Check its MT status
printf "--- 5. Symplectic Dual (C_perp) Computations & Verification ---\n";
printf "[*] Computing Symplectic Dual (C_perp)...\n";
C_perp := SymplecticDualLocal(C);

printf "[*] Verifying if C_perp is a Lambda-MT code...\n";
G_perp := GeneratorMatrix(C_perp);
is_MT_perp := true;
for i in [1..Nrows(G_perp)] do
    v := G_perp[i];
    v_shifted := MTShift(v, M_list, lambda_list);
    if not (v_shifted in C_perp) then
        is_MT_perp := false;
        break;
    end if;
end for;

if is_MT_perp then
    printf "    [+] VERIFIED: C_perp IS a valid Lambda-MT code under the same shifts.\n";
else
    printf "    [-] FAILED: C_perp is NOT a Lambda-MT code under the same shifts.\n";
end if;

printf "[*] Computing Symplectic Dual Minimum Distance (d_perp)...\n";
d_perp := ExactSymplecticWeight(C_perp, 9);
printf "    -> d_perp: %o\n\n", d_perp;

// 5. Compute Sum of C and C_perp
printf "--- 6. Hull and Sum Code Computations ---\n";
printf "[*] Computing Sum Code (C + C_perp)...\n";
C_sum := C + C_perp;
printf "[*] Computing Sum Code Minimum Distance (d_sum)...\n";
d_sum := ExactSymplecticWeight(C_sum, 9);
printf "    -> d_sum: %o\n\n", d_sum;

// 6. Compute Hull (Intersection)
printf "[*] Computing Hull (C meet C_perp)...\n";
C_hull := C meet C_perp;
dim_hull := Dimension(C_hull);
printf "    -> Dimension of Hull: %o\n\n", dim_hull;

// 7. Calculate Entanglement and Quantum Parameters
two_e := k - dim_hull;

// Bounding calculation
dq_lb := Min(d_perp, d_sum + 1);

// Quantum Parameters (Standard EAQECC derivations)
e := two_e div 2;
nq := (n div 2) + 1; 
kq := nq - k + e; 

printf "--- 7. Final Quantum Parameters & Signatures ---\n";
printf "Entanglement parameter (c or 2e): %o\n", two_e;
printf "Calculated e (2e div 2):          %o\n", e;
printf "Quantum Length (nq):              %o\n", nq;
printf "Quantum Dimension (kq):           %o\n", kq;
printf "Quantum Distance Bound (dq_lb):   >= %o\n", dq_lb;

printf "\n====================================================================\n";
printf "                      FINAL QUANTUM SIGNATURE                       \n";
printf "                     [[ %o, %o, >=%o ]] with c = %o              \n", nq, kq, dq_lb, two_e;
printf "====================================================================\n\n";

// Close the output file
UnsetOutputFile();

// print lst; // Output: [ 1, 0, 0, 0, 1, 1, 1, 0 ]
// // --------------------------------------------------------------------
// // MT Verification Function
// // --------------------------------------------------------------------
// function MTShift(v, M_list, lambda_list)
//     F_base := Parent(v[1]);
//     shifted_seq := [];
//     idx := 1;
//     for i in [1..#M_list] do
//         m := M_list[i];
//         lam := F_base ! lambda_list[i];
        
//         // Extract the current block
//         block := [ v[idx + j] : j in [0..m-1] ];
        
//         // Apply the $\lambda$-constacyclic right shift
//         shifted_block := [ lam * block[m] ] cat [ block[j] : j in [1..m-1] ];
        
//         shifted_seq cat:= shifted_block;
//         idx +:= m;
//     end for;
//     return Vector(F_base, shifted_seq);
// end function;

// // --------------------------------------------------------------------
// // Main Execution
// // --------------------------------------------------------------------

// // 2. Generate the classical code C
// G := Matrix(F, row_list);
// C := LinearCode(G);
// n := Length(C);
// k := Dimension(C);

// printf "--- Initial Classical Code ---\n";
// printf "Length (n): %o, Dimension (k): %o\n\n", n, k;

// // 3. Verify if C is an MT code
// is_MT := true;
// for i in [1..Nrows(G)] do
//     v := G[i];
//     v_shifted := MTShift(v, M_list, lambda_list);
//     if not (v_shifted in C) then
//         is_MT := false;
//         break;
//     end if;
// end for;

// if is_MT then
//     printf "[+] VERIFIED: The code IS a valid Multi-Twisted (MT) code.\n\n";
// else
//     printf "[-] FAILED: The code is NOT an MT code for the given M_list and lambda_list.\n\n";
// end if;

// // 4. Compute Symplectic Dual (using your search_math.m)
// printf "C_perp start \n";
// C_perp := SymplecticDualLocal(C);
// printf "d_perp start \n";
// d_perp := ExactSymplecticWeight(C_perp, 9);
// printf "Symplectic Dual Minimum Distance (d_perp): %o\n", d_perp;

// // 5. Compute Sum of C and C_perp
// printf "C_sum start \n";
// C_sum := C + C_perp;
// printf "d_perp start \n";
// d_sum := ExactSymplecticWeight(C_sum, 9);
// printf "Sum (C + C_perp) Minimum Distance (d_sum): %o\n", d_sum;

// // 6. Compute Hull (Intersection)
// C_hull := C meet C_perp;
// dim_hull := Dimension(C_hull);
// printf "Dimension of Hull: %o\n", dim_hull;

// // 7. Calculate Entanglement and Quantum Parameters
// two_e := k - dim_hull;

// // Bounding calculation
// dq_lb := Min(d_perp, d_sum + 1);

// // Quantum Parameters (Standard EAQECC derivations)
// e := two_e div 2;
// nq := (n div 2) + 1; 
// kq := nq - k + e; 

// printf "\n--- Final Quantum Parameters ---\n";
// printf "2e    = %o\n", two_e;
// printf "nq    = %o\n", nq;
// printf "kq    = %o\n", kq;
// printf "dq_lb = %o\n", dq_lb;
// printf "\nOutput Signature: [[%o, %o, >=%o]] with c=%o\n", nq, kq, dq_lb, two_e;