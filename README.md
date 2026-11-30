# Quantum Codes from Multi-Twisted Codes

This repository provides Magma programs to construct multi-twisted (MT) codes from their constituents, search for self-orthogonal and nearly self-orthogonal examples, and compute the parameters of the quantum stabilizer codes obtained from them using the symplectic construction and Quantum Construction X.

The workflow is: factor the block polynomials, construct constituent spaces, find  constituent spaces such that the resulting code is nearly self orthogonal using the characterization theorem, reconstruct a classical code, compute its symplectic dual and hull, and evaluate quantum distance bounds. Search results are compared with the local table in `src/bounds_table.m`.

## Mathematical background

### Multi-twisted codes and the doubled layout

Let $q$ be a prime power, let $m_1,\ldots,m_r$ be positive integers, and let $\lambda_1,\ldots,\lambda_r\in\mathbb F_q^\times$. Put $N=\sum_{i=1}^r m_i$. Write a vector in $\mathbb F_q^N$ as $c=(c^{(1)}\mid\cdots\mid c^{(r)})$, where $c^{(i)}$ has length $m_i$.

A linear code $C\subseteq\mathbb F_q^N$ is **$\Lambda$-multi-twisted** if it is invariant under the simultaneous block shift

$$
T_\Lambda(c)=\bigl(T_{\lambda_1}(c^{(1)})\mid\cdots\mid T_{\lambda_r}(c^{(r)})\bigr),
$$

where

$$
T_{\lambda_i}(c_0,\ldots,c_{m_i-1})
=(\lambda_i c_{m_i-1},c_0,\ldots,c_{m_i-2}).
$$

Equivalently, it is an $\mathbb F_q[x]$-submodule of

$$
\prod_{i=1}^{r}\mathbb F_q[x]/\langle x^{m_i}-\lambda_i\rangle,
$$

with multiplication by $x$ implementing this shift.

**In this repository the full classical length is $N=2n$, and the full number of blocks is $2\ell$.** The user supplies one half:

$$
M=(m_1,\ldots,m_\ell),\qquad
\Lambda=(\lambda_1,\ldots,\lambda_\ell),\qquad
n=\sum_{i=1}^{\ell}m_i.
$$

The scripts use

$$
M_{\mathrm{full}}=(M,M),\qquad
\Lambda_{\mathrm{full}}=(\lambda_1,\ldots,\lambda_\ell,
\lambda_1^{-1},\ldots,\lambda_\ell^{-1}).
$$

Thus codewords have the layout $(a\mid b)\in\mathbb F_q^{2n}$, with all $\ell$ blocks of $a$ followed by all $\ell$ blocks of $b$. In the source, `n_half = n`, `n_full = 2*n`, and each constituent row has `2*ell` entries.

The factor/trace reconstruction implemented here requires $\gcd(m_i,q)=1$ for every block: it uses square-free block polynomials and divides by $m_i$ in $\mathbb F_q$.

For further details of the MT-code theory and constituent construction, see **the accompanying article (arXiv link to be added)**.

### The symplectic matrix and dual

For row vectors $u=(a\mid b)$ and $v=(a'\mid b')$, the convention used in the code is

$$
\langle u,v\rangle_S=uJv^{\mathsf T}
=a\cdot b'-b\cdot a',\qquad
J=\begin{pmatrix}0&I_n\\-I_n&0\end{pmatrix}.
$$

In one-based indexing, $J_{i,n+i}=1$ and $J_{n+i,i}=-1$ for $1\le i\le n$; every other entry is zero. In characteristic two, $-1=1$.

If $G$ is a generator matrix for $C$, then

$$
C^{\perp_S}=\{v\in\mathbb F_q^{2n}:GJv^{\mathsf T}=0\},
\qquad \dim C^{\perp_S}=2n-\dim C.
$$

The implementation forms `M := G * J` and uses `LinearCode(NullSpace(Transpose(M)))`. The transpose accounts for Magma's row-nullspace convention. Self-orthogonality means $C\subseteq C^{\perp_S}$, equivalently $GJG^{\mathsf T}=0$. The **symplectic hull** is $H=C\cap C^{\perp_S}$.

The relevant weight counts nonzero coordinate pairs:

$$
\operatorname{swt}(a\mid b)=\#\{i:(a_i,b_i)\ne(0,0)\}.
$$

For a nonzero linear code $A$, write $d_S(A)=\min_{0\ne v\in A}\operatorname{swt}(v)$. This differs from ordinary Hamming weight on the $2n$ individual coordinates. The search logs' distances for $C$, $C^{\perp_S}$, and their sum are symplectic distances or certified lower bounds on them.

### SCR factors, CR pairs, and constituents

For a monic irreducible polynomial $f$ of degree $d$ with $f(0)\ne0$, define its monic reciprocal by

$$
f^*(x)=f(0)^{-1}x^d f(x^{-1}).
$$

| Term | Meaning in this repository |
| --- | --- |
| **SCR** | A self-reciprocal irreducible factor: $f=f^*$. |
| **CR pair** | A pair of distinct reciprocal irreducible factors $(f,f^*)$. The code uses ordinary reciprocity, without coefficient conjugation. |
| $F_f$ | The constituent field $\mathbb F_q[x]/\langle f\rangle$, of size $q^{\deg f}$. |
| `eps[f][i]` | Equals 1 when $f$ divides the $i$th full block polynomial, and 0 otherwise. |
| $C_f$ | An $F_f$-linear constituent space whose coordinates are indexed by the full $2\ell$ blocks; inactive coordinates are zero. |

The inverse-twist second half ensures that reciprocal partners occur among the full block factors. `scr` lists SCR factors; `cr` lists the individual factors in CR pairs; `cr_pairs` lists pairs. `C_scr[f]` and `C_cr[f]` hold constituent basis rows keyed by these polynomials.

The constituent construction also uses a **weighted** symplectic matrix

$$
J_W=\begin{pmatrix}0&W\\-W&0\end{pmatrix},\qquad
W=\operatorname{diag}(w_i),\qquad
w_i=L/m_i,\qquad
L=\operatorname{lcm}_i\bigl(m_i\operatorname{ord}(\lambda_i)\bigr),
$$

restricted to active blocks and interpreted in the constituent field. This is distinct from the full-coordinate matrix $J$. Reciprocal-field maps evaluate a field element's polynomial representative at the inverse root; CR pairing additionally uses $\tau(a\mid b)=(b\mid-a)$.

### Quantum parameters

Let $C\subseteq\mathbb F_q^{2n}$ have dimension $k$, and put

$$
H=C\cap C^{\perp_S},\qquad 2e=k-\dim H.
$$

**Self-orthogonal case.** Proposition II.2 gives

$$
[[n,n-k,d_Q]]_q,\qquad
d_Q=\begin{cases}
d_S(C^{\perp_S}),&C=C^{\perp_S},\\
\operatorname{swt}(C^{\perp_S}\setminus C),&C\ne C^{\perp_S}.
\end{cases}
$$

**Non-self-orthogonal case.** Theorem III.4 gives a self-orthogonal extension of length $2(n+e)$ and dimension $k$, hence

$$
[[n+e,n-k+e,d_Q]]_q.
$$

Its distance satisfies

$$
\begin{aligned}
d_Q&\ge\min\left\{
\operatorname{swt}(C^{\perp_S}\setminus H),
\operatorname{swt}\bigl((C+C^{\perp_S})\setminus C\bigr)+1
\right\}\\
&\ge\min\{d_S(C^{\perp_S}),d_S(C+C^{\perp_S})+1\}.
\end{aligned}
$$

Here the weight of a set means its minimum nonzero symplectic weight, with the paper's convention for an empty minimum. These are ordinary quantum stabilizer constructions; $e$ counts added coordinate pairs. See [Ezerman et al., Proposition II.2 and Theorem III.4, equations (III.5)–(III.7)](https://arxiv.org/pdf/2405.15057).

Applying the construction to $D=C^{\perp_S}$ gives

$$
e_D=n-k+e,\qquad
[[n+e_D,k-n+e_D,d_{Q(D)}]]_q.
$$

The original search engine evaluates both constructions. Its dual-side screening bound is $\min\{d_S(C),d_S(C+C^{\perp_S})+1\}$. The self-orthogonal branch for $C$ starts from $d_S(C^{\perp_S})$. Both engines may then compute an exact quantum distance using the self-orthogonal stabilizer. The sharper set-difference refinement is not enabled in their current evaluation paths.

## Repository structure

```text
.
|-- README.md
|-- src/
|   |-- factor_field_vs.m
|   |-- constituents.m
|   |-- reconstruction.m
|   |-- bounds_table.m
|   |-- search_math.m
|   |-- main1.m
|   |-- search_math_2.m
|   |-- main2.m
|   |-- param_search.m
|   |-- validate/
|   |   |-- validate.m
|   |   |-- validate1.m
|   |   |-- validate2.m
|   |   |-- validate_new.m
|   |   `-- test_hang.m
|   |-- results/                 # Archived outputs; new runs also write here
|-- data/
|   |-- Best_Known/              # Saved examples and parameter spreadsheet
|   |-- Record_Breaking/         # Saved search results
```

## Source files and interfaces

### `factor_field_vs.m`

`FactoriseAndBuildFields(full_m, full_lam, q)` factors the full block polynomials, deduplicates their irreducible factors, classifies reciprocity, builds support indicators, and constructs extension fields. Its return order is:

```magma
scr, cr, cr_pairs, fac, eps, F_scr, F_cr_pair, F_cr :=
    FactoriseAndBuildFields(full_m, full_lam, q);
```

`F_scr` and `F_cr` are keyed by factors; `F_cr_pair` is keyed by pairs. Optional arguments `PrintRoots := true` and `RootLogPath := "path.txt"` report the chosen roots. For degree-one factors, the root is `-Coefficient(f, 0)`; otherwise it is `F_f.1`.

### `constituents.m`

`MakeConstituents(scr, cr_pairs, eps, F_scr, F_cr, q, m_list, lambda_list)` takes the **half-length** parameter lists and returns `C_scr, C_cr`.

- One SCR factor, if present, is chosen for an unrestricted random constituent. This permits non-self-orthogonality.
- Other SCR constituents are sampled subject to weighted self-orthogonality, including the reciprocal-field involution for higher-degree factors.
- For a CR pair, the first space is random. A subspace of its weighted orthogonal complement is mapped to the partner using the reciprocal-field map and $\tau$.
- Every returned row is padded to `2*#m_list` coordinates. A zero constituent is represented by a single zero row.

The resulting code's actual hull is computed after reconstruction; the sampler does not prescribe a fixed value of $e$.

### `reconstruction.m`

`ReconstructMTCode(q, full_m, fac, C_w_dict, F_fields)` expands constituent bases into vectors over $\mathbb F_q$. It returns a sequence of spanning vectors, **not a `LinearCode` object**.

For a constituent vector $\delta_f$ and a root $\alpha_f$ of $f$, its contribution to coordinate $j$ in block $i$ is

$$
\frac{1}{m_i}\operatorname{Tr}_{F_f/\mathbb F_q}
\left(\gamma\,\delta_{f,i}\,\alpha_f^{-j}\right),
\qquad 0\le j<m_i,
$$

where $\gamma$ runs through $1,\alpha_f,\ldots,\alpha_f^{\deg f-1}$. Taking the $\mathbb F_q$-span combines all constituent contributions.

The optional `RootMap` associative array selects roots by factor; `PrintRoots` and `RootLogPath` report them. Constituent entries and root choices must describe the same field representation. Changing a root without transporting the constituent data can change the reconstructed code.

### `search_math.m` and `main1.m`

`search_math.m` loads the factor, constituent, reconstruction, and bounds modules. It provides symplectic duals, symplectic Gram–Schmidt, `BuildSymplecticExtension`, additive-code conversion, distance routines, `ComputeQuantumBounds`, and CSV export.

`ComputeQuantumBounds(C, C_perp_s, C_sum, target_d, q, global_bounds)` evaluates constructions from both $C$ and $C^{\perp_S}$. It filters using the stored bounds, computes symplectic distance bounds, and attempts exact quantum-distance computation for qualifying candidates. When exact computation improves the bound, the result replaces `dq_lb` or `dq_lb_perp`.

`main1.m` drives sampling, reconstruction, duplicate detection, evaluation, and export. Its current settings are GF(3), `TARGET_D := 10`, and 10 trials. Inside the loop, `m_list := [5,10,10]` and `lambda_list := [2,1,1]` are hard-coded: the configured pools are not currently sampled. Outputs go under `results/search/<seed>/`; signatures are stored in `results/search/seen_q<q>_len<len>.txt`.

### `search_math_2.m` and `main2.m`

`search_math_2.m` shares the underlying reconstruction and distance helpers, but evaluates only the quantum construction from $C$. It still computes $C^{\perp_S}$ and $C+C^{\perp_S}$ to obtain the distance bound. It keeps `dq_lb`, the stored lower/upper bounds, and a separate `dq_e` field.

`main2.m` uses this interface. Its current configuration searches a list of three-block parameter pairs over GF(4), using nontrivial field elements as twists. It skips pairs with `n_half > 60`; it starts with 10,000 trials per pair and assigns `MAX_TRIALS := 100` when `n_half > 40`. Since that variable is changed in the outer loop, the reduced limit persists for later pairs unless reset. It also records the field/reconstruction roots for the first trial of each pair.

Outputs go under `results/search1/M_<...>_lam_<...>_q<q>/`. Per-pair CSV files contain hits; `results/search1/data_ga.csv` contains all evaluated, unfiltered trials. Duplicate signatures are kept under `results/search1/processed/`.

**Keep each driver paired with its matching math file.** Their `qinfo` tuples differ:

| Index | `search_math.m` | `search_math_2.m` |
| --- | --- | --- |
| 1–3 | `code_type, self_orth, two_e` | Same |
| 4 | `e_perp` | `e` |
| 5–8 | `dc, d_perp, d_sum, dq_lb` | Same |
| 9 | `dq_lb_perp` | `lo_c` |
| 10 | `nq` | `hi_c` |
| 11 | `kq` | `nq` |
| 12 | `nq_perp` | `kq` |
| 13 | `kq_perp` | `dq_e` |
| 14 | `skip_reason` | `achiev` |
| 15 | `achiev` | `skip_reason` |
| 16 | `achiev_perp` | No entry |

The CSV procedure signatures also differ:

```magma
// search_math.m: csvinfo is the tuple assembled by main1.m.
ExportTrialToCSV(csv_path, trial, m_list, lambda_list, q,
    csvinfo, qinfo, G, scr, cr, C_scr, C_cr);

// search_math_2.m
ExportTrialToCSV(csv_path, trial, m_list, lambda_list, q,
    n_half, Dimension(C), Dimension(C_sum), qinfo, G,
    scr, cr, C_scr, C_cr);
```

### Distance and output interpretation

- `ExactSymplecticWeight(C, cap)` calls `MinimumWeight` on the additive representation when `Dimension(C) <= 80`. For larger dimensions it searches only through `cap`; a return value of `cap + 1` means **distance at least `cap + 1`**, not necessarily equality. Exact computation can still be expensive below the cutoff.
- `-1` is a sentinel for a zero code or an uncomputed distance, depending on context. It is not a distance.
- A positive `TARGET_D` selects parameter windows in the stored bounds; it does not enforce `d_Q >= TARGET_D` on every exported row. Setting it to `-1` disables that target-window filter, but a small-upper-bound filter remains.
- In version 2, `dq_e` can contain the input lower bound when exact computation was skipped, or remain `-1`. Its CSV label `dq_exact` does not certify exactness. Also, `achiev` uses `dq_lb`, so an improvement found only in `dq_e` is not reflected in the record label. The exact-distance diagnostic currently prints `dq_e` where it should print the local variable `temp`.
- `main1.m`'s current CSV header omits the `d_scr` and `d_cr` columns emitted by its exporter. Check the exporter before interpreting those CSV columns. Constituent distances in these columns are ordinary Hamming distances over the constituent fields.

### `validate/validate_new.m`

This script verifies a supplied generator matrix rather than performing a random search. Currently it contains a 29-row, 66-column matrix over GF(3), with full block lengths `[1,16,16,1,16,16]` and twists `[2,1,1,2,1,1]`. It:

1. Builds $C$ and reports its length and dimension.
2. Checks that each generator's blockwise twisted shift belongs to $C$.
3. Computes $C^{\perp_S}$ and checks its MT closure under the same full twist list.
4. Computes symplectic distances for the dual and the sum, the hull dimension, and a quantum distance lower bound.
5. Writes a report to `Quantum_Code_Appendix_Proof.txt` in the working directory.

**Its final parameter formulas need correction before using it as a general parameter verifier:** it currently sets `nq := (n div 2) + 1` and `kq := nq - k + e`. For this script's `n = Length(C)`, the construction requires `nq := (n div 2) + e` and `kq := (n div 2) - k + e`. It does not construct the extended stabilizer or compute its exact quantum distance. Use the direct computation example below for those steps.

Other validation scripts are:

| File | Checks |
| --- | --- |
| `validate/validate.m` | Fixed binary QC examples: dimensions, self-orthogonality, quantum length/dimension; dual distance for the length-15 example only. |
| `validate/validate1.m` | Random constituent reconstruction, MT closure, dual extraction/reconstruction, and analytic constituent duals. Self-orthogonality is reported but is not required for a pass. |
| `validate/validate2.m` | Fixed binary QC examples: dimensions, exhaustive symplectic distances, the identity $C^{\perp_S}=\tau(C^{\perp_E})$, and a polynomial dual formula. |

`bounds_table.m` supplies stored bounds through `GetBoundsTable(q)`. `param_search.m` searches block/twist parameter candidates; it does not construct and evaluate all resulting quantum codes.

## Running the programs

Install a licensed copy of **Magma** with its coding-theory functionality, and ensure `magma` is on `PATH`. These are Magma `.m` files, not MATLAB scripts. Python is not required by the search pipeline. The drivers invoke `mkdir -p`, so the commands below assume a Unix-like environment, such as Linux or WSL with Magma installed there.

Run from `src/` because the scripts use relative `load` paths. Starting at the repository root:

```bash
cd src
mkdir -p results/logs

# Choose the search driver after editing its configuration.
magma -b main1.m </dev/null > results/logs/main1.log 2>&1
magma -b main2.m </dev/null > results/logs/main2.log 2>&1

# Parameter search and validation utilities (run individually as needed).
magma -b param_search.m </dev/null > results/logs/param_search.log 2>&1
magma -b validate/validate.m </dev/null > results/logs/validate.log 2>&1
magma -b validate/validate1.m </dev/null > results/logs/validate1.log 2>&1
magma -b validate/validate2.m </dev/null > results/logs/validate2.log 2>&1
magma -b validate/validate_new.m </dev/null > results/logs/validate_new.log 2>&1
```

`-b` suppresses the banner; redirecting stdin from `/dev/null` lets the process finish after loading the script. See the [Magma command-line documentation](https://magma.maths.usyd.edu.au/magma/handbook/text/47). To use a fixed random seed, for example:

```bash
magma -b -S 12345 main1.m </dev/null > results/logs/main1_seed12345.log 2>&1
```

Saved duplicate signatures still affect repeated runs with the same seed. Preserve or separately archive the corresponding state files when comparing experiments. Internal result files use `PrintFile`, so rerunning a driver can append rows and headers to existing files.

For interactive work, start `magma` from `src/`, then enter `load "search_math.m";`. The library files define functions; loading them alone does not start a search. Load just one math version in a session because the two versions define functions with the same names.

## Reconstructing a code from known constituents

You need the base field, block lengths, twists, constituent basis rows, and the field/root representation used for those rows. A list of constituent dimensions alone does not determine the code.

The following complete example uses GF(3), one block of length 2 in each half, and a single nonzero constituent at $f=x-1$. Save it as `src/reproduce.m`. To reconstruct your own code, replace the parameters and the marked constituent assignment while retaining the field and support checks.

```magma
load "search_math.m";
SetColumns(0);

q := 3;
Fq := GF(q);
m_list := [2];
lambda_list := [Fq!1];
assert #m_list eq #lambda_list;
assert &and[mi gt 0 and Gcd(mi, q) eq 1 : mi in m_list];
assert &and[lam ne 0 : lam in lambda_list];

n_half := &+m_list;
full_m := m_list cat m_list;
full_lam := lambda_list cat [lam^(-1) : lam in lambda_list];
scr, cr, cr_pairs, fac, eps, F_scr, F_cr_pair, F_cr :=
    FactoriseAndBuildFields(full_m, full_lam, q);

F_fields := AssociativeArray();
for f in scr do F_fields[f] := F_scr[f]; end for;
for f in cr do F_fields[f] := F_cr[f]; end for;

// Supply a sequence of basis rows over F_fields[f] for every factor.
// Each row has #full_m entries; inactive coordinates must be zero.
C_w_dict := AssociativeArray();
for f in fac do
    Ff := F_fields[f];
    C_w_dict[f] := [[Ff!0 : i in [1..#full_m]]];
end for;

// Example constituent assignment: replace with your own data.
P := Parent(fac[1]);
f := P.1 - 1;
Ff := F_fields[f];
C_w_dict[f] := [[Ff!1, Ff!0]];

for f in fac do
    for row in C_w_dict[f] do
        assert #row eq #full_m;
        for i in [1..#full_m] do
            assert eps[f][i] eq 1 or row[i] eq 0;
        end for;
    end for;
end for;

words := ReconstructMTCode(q, full_m, fac, C_w_dict, F_fields
    : PrintRoots := true);
if #words eq 0 then
    C := LinearCode(ZeroMatrix(Fq, 1, 2*n_half));
else
    C := LinearCode(Matrix(Fq, [Eltseq(v) : v in words]));
end if;

// The search drivers also skip zero codes. Treat that case separately.
assert Dimension(C) gt 0;
C_perp := SymplecticDualLocal(C);
C_sum := C + C_perp;
H := C meet C_perp;
k := Dimension(C);
assert Dimension(C_perp) eq 2*n_half - k;
assert (k - Dimension(H)) mod 2 eq 0;
e := (k - Dimension(H)) div 2;

print "Generator matrix:", BasisMatrix(C);
print "Classical length, dimension:", Length(C), k;
print "Self-orthogonal:", C subset C_perp;
print "Hull dimension, e:", Dimension(H), e;
print "Quantum length, dimension:", n_half + e, n_half - k + e;

// Direct exact symplectic distances for this small example.
// Unlike the search wrapper, these calls do not impose a weight cap.
dc := MinimumWeight(SymplecticToAdditiveCode(C));
dp := MinimumWeight(SymplecticToAdditiveCode(C_perp));
ds := MinimumWeight(SymplecticToAdditiveCode(C_sum));
d_lower := (C subset C_perp) select dp else Min(dp, ds + 1);
print "d_S(C), d_S(dual), d_S(sum):", dc, dp, ds;
print "Quantum distance lower bound:", d_lower;

// Construct the actual stabilizer and compute its quantum distance.
// For self-orthogonal C, this returns C itself and e_check = 0.
C_stab, e_check := BuildSymplecticExtension(C, n_half);
assert e_check eq e;
assert Length(C_stab) eq 2*(n_half + e);
assert Dimension(C_stab) eq k;
assert C_stab subset SymplecticDualLocal(C_stab);
Qcode := QuantumCode(BasisMatrix(C_stab) : ExtendedFormat := true);
d_exact := MinimumWeight(Qcode);
printf "Quantum code: [[%o, %o, %o]]_%o\n",
    n_half + e, n_half - k + e, d_exact, q;
```

The final call uses Magma's [extended-format quantum-code constructor](https://magma.maths.usyd.edu.au/magma/handbook/text/2036). Exact distance computation may be costly for larger inputs; omit those calls when only length, dimension, and hull information are needed.

Run the saved example from `src/`:

```bash
magma -b reproduce.m </dev/null > results/logs/reproduce.log 2>&1
```

### Other input forms

**Separate SCR and CR dictionaries.** If `C_scr` and `C_cr` already contain basis-row sequences over the fields built above, replace the example's `C_w_dict` initialization/assignment with:

```magma
C_w_dict := AssociativeArray();
for f in Keys(C_scr) do C_w_dict[f] := C_scr[f]; end for;
for f in Keys(C_cr) do C_w_dict[f] := C_cr[f]; end for;
```

Include zero constituents explicitly if using the example's validation loop. If the supplied data are matrices `G_f`, convert each to rows with `[Eltseq(G_f[i]) : i in [1..Nrows(G_f)]]`. If they are subspaces, use `[Eltseq(v) : v in Basis(C_f)]`. Expand rows given only on active coordinates into the full `2*ell` positions using `eps[f]`.

**Random constituents.** After factorization, generate dictionaries with:

```magma
C_scr, C_cr := MakeConstituents(scr, cr_pairs, eps,
    F_scr, F_cr, q, m_list, lambda_list);
```

Then merge them as above and continue with reconstruction.

**A non-self-orthogonal example.** In `reproduce.m`, replace the single assignment at $f=x-1$ with:

```magma
C_w_dict[f] := [[Ff!1, Ff!0], [Ff!0, Ff!1]];
```

The resulting code has $k=2$, zero-dimensional hull, and $e=1$; the same computation builds its length-6 self-orthogonal extension and a quantum code of length 3 and dimension exponent 1.

**A full generator matrix or spanning words.** Skip factorization and reconstruction. Load `search_math.m`, define `C := LinearCode(G)` for a matrix over GF(q), or `C := LinearCode(Matrix(Fq, rows))` for a nonempty row list. Require even length and the layout $(a\mid b)$; set `n_half := Length(C) div 2` and continue from the dual/hull computation. This computes quantum parameters without assuming MT structure. MT membership requires an additional block-shift check, as in `validate_new.m`.

**Stored constituent lists or CSV fields.** Match every basis matrix to its factor, support, and extension field. In the exports, `;` separates elements/rows and `|` separates constituents; these strings are not directly executable Magma syntax. `CleanGenName` changes `$.1` to `x`, so distinguish that field-generator symbol from the polynomial indeterminate when restoring entries. There is currently no general CSV importer in the repository. Prefer explicit Magma assignments using `F_fields[f]` and its generator; preserve the logged roots when reproducing a result.

**The search evaluator instead of direct verification.** After constructing `C`, `C_perp`, and `C_sum`, the original engine can be called with:

```magma
global_bounds := AssociativeArray();
global_bounds[q] := GetBoundsTable(q);
qinfo := ComputeQuantumBounds(C, C_perp, C_sum, -1, q, global_bounds);
print qinfo;
```

This applies the search filters and returns the 16-entry tuple documented above. For an unconditional parameter/distance check of a supplied code, use the direct dual, hull, extension, and `MinimumWeight` calls in `reproduce.m`. To evaluate the construction from the dual as well, apply the same direct procedure with `C_perp` as the input code.
