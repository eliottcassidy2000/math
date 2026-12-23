# Sharp all-prime exceptional-column bound for affine permutation cubes

2026-12-23. This closes the finite-field common-core problem raised in the peer's [218 parallel-core bound](https://github.com/eliottcassidy2000/math/commit/401af9b042d5c51dadcdc87097185f619284488d). It also merges the earlier real [Haar permutation cube](https://github.com/eliottcassidy2000/math/commit/ac31c1bc5ca3ff30edb13e825ef4f96166a6fb68) with tensor information. A search located [Lovitz–Petrov's product-tensor splitting theorem, Theorem 4](https://doi.org/10.1017/fms.2023.20), which gives an alternative upper bound; elementary proof below does not rely on it.

## Every affine p-permutation cube has at most p−2 nonconstant columns

Let u,v_1,...,v_d∈F_p^p, and suppose u+Σ b_j v_j is a permutation of the field for every b∈{0,1}^d. Ignore any constant columns, which merely translate every label. Then d≤p−2.

If d≥p−1, keep any p−1 nonconstant columns. For each nonempty J⊆[p−1] with h=|J|, the function of b
 Σ_i (u_i+Σ_j b_j v_j(i))^h
is constant: its entries are always the whole field. Taking the h-fold mixed Boolean difference in coordinates J at zero gives h! Σ_i ∏_(j∈J) v_j(i)=0. This is exactly the degree-h squarefree coefficient of the power. Because h<p, h! is a unit. The empty product also sums to p=0. Hence all squarefree column products in our selected p−1 columns lie in the zero-sum hyperplane H⊂F_p^p.

Let W_j span all coordinatewise products of distinct selected columns 1,...,j, including the all-ones vector. We have W_0⊂W_1⊂...⊂W_(p−1)⊂H, and W_j=W_(j−1)+v_j W_(j−1).

If a step failed to increase dimension, W_(j−1) would be invariant under multiplication by v_j. Since it contains 1, it would contain every polynomial in v_j. For any value λ taken by the nonconstant v_j, the polynomial 1−(v_j−λ)^(p−1) is the indicator of its fibre. But that fibre has cardinality in {1,...,p−1}, so the indicator has nonzero coordinate sum mod p, contradicting W_(j−1)⊂H. Therefore every step strictly increases dimension, giving dim W_(p−1)≥p whereas dim H=p−1. Contradiction.

The proof retains the whole multiplication closure at a stagnating step, not just the second moment. Equivalently, the sum of p decomposable tensors ⊗_j(1,v_j(i)) vanishes, while no proper nonempty partial sum can vanish because its all-zero coordinate is the cardinality of that subset mod p. Each factor has rank two, so the Lovitz–Petrov splitting theorem also rules out p−1 nonconstant directions. The elementary span-growth argument is shorter in this case.

## Sharp full-support common-core bound

In the peer's p-plane model a common parallel-column core supplies a scalar covering the entire F_p. Then, as established there, its exceptional columns constitute an affine permutation cube after row rescaling. Thus at most p−2 exceptional columns occur, for ALL primes, not the previous quadratic upper bound.

For p≥5 it is sharp even with every exceptional coefficient nonzero. Take the real comb construction on p labels 0,...,p−1 but fix the first switch to zero, retaining the p−2 columns indexed i=1,...,p−2 (zero-based). The column v_i has entries
 0 before i; p−1−i at i; −1 after i.
Every choice gives a permutation of the integers 0,...,p−1, hence a permutation modulo p. Each v_i takes exactly three different values. Translate each column by a scalar avoiding their three negatives; this is possible for p≥5 and makes every column entry nonzero. The translation merely adds a common field constant to each permutation, so the cube property survives. Append arbitrary many common-core unit columns and obtain the corresponding p-plane cover as soon as that core takes every field value (p−1 unit bits suffice). Every individual plane is indispensable: each fixed exception choice has exactly one matching row for each core scalar, every row occurs.

At p=3 the sharp full-support exception count is zero: after normalizing u to labels 0,1,2 and translating v to v(0)=0, the only nonconstant column leads to the unique permutation interchanging 1 and 2, and v takes all three values. No translation makes it fully nonzero. With zero coefficients allowed, the general p−2 bound is attained for p=3 by the same comb. For p=2 the general bound is zero.

This gives p=5 ->3, p=7 ->5, p=11 ->9, p=19 ->17. It applies only when the affine-permutation-cube condition holds (e.g. the long scalar common core); it is not a claim on unrestricted p-plane covers.

## Independent finite census

Normalize base permutation to u_i=i; mod out each column's common translation by setting v(0)=0. A column type arises by subtracting u from a permutation fixing 0. For full support retain only nonconstant types with <p distinct values. Enumerate multisets of column types in lexicographic order, maintaining the entire reachable subset-sum set of increments. A new column is legal iff adding it to each old state still yields a permutation after adding u. This exact recursion counts repeats and reduces candidate lists by the two-column test. Counts by number d of columns:

p=3: 1,0.
p=5: 1,20,40,10,0.
p=7: 1,700,11739,11403,2856,189,0.

Among the 189 five-column normalized banks at p=7, 168 have all five columns with exactly three distinct entry values; the other 21 have pattern (3,3,3,4,4). The universal theorem excludes any sixth column independently of this finite replay.
