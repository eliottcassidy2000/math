# Near-minimum Plasma observations preserve additive energies up to an explicit tariff

Source: [Plasma sparse-values proof, pinned lines 1101–1630](https://github.com/plasma-ai/collatz/blob/356812b5f350b4c518d42897b2b8d17495ff7754/paper/parts/p05_non_reaching_orbits/sparse_values.tex#L1101-L1630), and [subexponential signed separation](https://github.com/eliottcassidy2000/each-problem/commit/161fd9c37f7a8389adfa54fa919d4bd5b85c9f6e). We give a converse **up to a controlled multiplicity**, particularly useful on zero-drift profiles. This is not a better distinct-image exponent.

## Notation

Use the source's retained family A_m of positive starts, common counts, observation times r_i, common multipliers L_i=3^{a_i}2^{-r_i}, B=floor(bm), real profile F_i=F(τ_i), future minima h_i, rises d_i=h_(i+1)−h_i. Its normalized sites satisfy W_i=y_i/L_i=x+O(2^{o(m)}) uniformly. Symbols are (y_i mod 2^B,v_i) with
    v_i=floor(2^(m h_(i+1)) (W_(r_i+B)−W_i)).
Terminal residue and fixed symbols are common to all starts. Let J be any admissible observed set in the separation theorem, and U_J the corresponding observation image. We write kA for k-fold sumset (repetitions allowed), r_k(A,t) for ordered representation multiplicity, and E_k(A)=sum_t r_k(A,t)^2. Likewise for U_J in its abelian symbol group.

Let Q_m be any subexponential positive integer budget, log Q_m=o(m). All statements below hold uniformly for 1≤k≤Q_m, for sufficiently large m on the source's retained sequence.

Define the nonfixed observed index set J* by excluding the forced common symbols and terminal index. Set
    τ_J = sum_(i∈J*, i≠1) min(b,F_i) + sum_(i∈J*) d_i.
Because r_1=0, its exact site sum is already the start sum, so it need not be charged in the first term. In the source the initial index is fixed anyway.

## Theorem: near-Freiman transfer with an explicit fiber bound

Every k-fold observed symbol sum determines the actual k-fold start sum by subexponential signed separation. Conversely, for a fixed start sum, the number of distinct observed k-fold sum vectors is at most
    C_m = 2^((τ_J+o(1))m).
In particular
    |k A_m| ≤ |k U_J| ≤ C_m |k A_m|,
    E_k(A_m)/C_m ≤ E_k(U_J) ≤ E_k(A_m).
More generally, for each fixed real p≥1 the pth representation norm power obeys
    C_m^(1−p) sum_t r_k(A_m,t)^p
      ≤ sum_z r_k(U_J,z)^p
      ≤ sum_t r_k(A_m,t)^p.
This last comparison is for finite p, not a claim of equality of representation multisets.

Proof. The forward assertion follows by applying signed separation to the difference of two sums, of l1 norm at most 2Q_m. The same argument also gives injectivity from A_m into U_J at k=1. For the converse, fix the actual start sum t. At index i any k-tuple representing t has
    sum_j y_i(x_j)=L_i(t+O(k 2^{o(m)})).
Since L_i=2^((F_i+o(1))m) and k≤2^{o(m)}, this exact integer is confined to an interval of length at most 2^((F_i+o(1))m); its residue therefore has at most 2^((min(b,F_i)+o(1))m) values. At i=1 the sum is t exactly. This counts actual **residue sums**, not individual paths.

For the second entry, each normalized increment in [r_i,r_i+B) is nonnegative, equals e_r/(3L_r), and satisfies L_r≥2^((h_i+o(1))m) because F(t)≥h_i for t≥τ_i (rounding costs only O(1/m)). Summing O(m) terms gives
    0≤v_i≤2^((h_(i+1)−h_i+o(1))m)=2^((d_i+o(1))m).
Hence its k-fold sum lies in an interval of length at most 2^((d_i+o(1))m). Counting jointly by the product of the two upper bounds, then multiplying over the finitely many nonfixed observed positions, proves C_m. Fixed entries contribute one value because k is fixed.

The k-sum evaluation map onto start sums partitions representation vectors into at most C_m cells per start sum and preserves total ordered multiplicity in each fiber. For nonnegative counts r_1,...,r_c with sum r, the inequalities c^(1−p)r^p≤sum r_j^p≤r^p give the desired norm comparison.

## Zero drift is much sharper than a general high profile

If H=h_(n+1)=0, monotonicity gives every d_i=0 and the source chooses F_i≤ε at the observation times. This holds even if F has substantial excursions between those times. Then τ_J≤n ε. At exactly flat F≡0 the exponent tariff is zero:
    |kU_J|=|kA_m| 2^{o(m)},  E_k(U_J)=E_k(A_m) 2^{o(m)}.
For zero future-infimum drift the exponents differ by at most nε (or (p−1)nε for pth norms); recall nε=O(K^−4) in the source. This is a two-way comparison of all fixed-order additive energy **exponents**, not just the one-way relation implication.

For any k≤Q_m, A_m⊂[1,2^m] implies |kA_m|≤k2^m and hence
    E_k(U_J) ≥ |A_m|^(2k)/(k2^m C_m).
Thus in a near-flat high-cardinality profile the observed symbols necessarily have many genuine additive coincidences at every fixed order. It is not legitimate to model those named symbols as fresh independent coordinate words solely because the parity maps are bijections.

The bound does not automatically improve the source exponent 0.908296…: the lower bound is compatible with highly additively structured starts, and for increasing future minima τ_J can be large. An improvement would require a strict upper bound on these *actual* energies or an independent exclusion of such structured start sets. The distinction between true starts and abstract coordinate fibers is essential.

## Archive joins

- [Non-Freiman-faithful interior order](https://github.com/eliottcassidy2000/math/commit/bda350c0b6815906d514547c6c46e391772a03b6): passing a sparse local relation test does not generally identify global arithmetic.
- [Coincident-channel linear certificate](https://github.com/eliottcassidy2000/math/commit/5c4217b4af23dcc5e425eda57cc4929e769d8488): an exact named linear relation can give a separate read decomposition.
- [Birthday physical local cluster](https://github.com/eliottcassidy2000/math/commit/dd4bcd0e7e423b15eea6a3516b587bff6693edc3): conditional cluster weights must be separated from global moments.
- [Duration Fourier phase](https://github.com/eliottcassidy2000/math/commit/ab9b061e903d847a24d3eb38e3284c4d12dc4585): additive moment cancellation is a different question from exact pair separation. Here higher additive-energy transfer follows from bounded literal archimedean offsets and named symbols, not from duration isometry alone.
