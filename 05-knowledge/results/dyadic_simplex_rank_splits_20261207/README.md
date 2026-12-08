# The two ways to spend a reciprocal simplex budget

Anchors: [dyadic sandwich and wheel](../simplex_tournament_mod18_20261205/TWIN-WHEEL-CONDUCTOR-TILING-PRODUCT.md), [mixed simplex bases](../simplex_tournament_mod18_20261205/MIXED-SIMPLEX-BASES.md), [golden/Moore/smooth dimension ledger](../golden_quintic_moore_simplex_dimensions_20261207/README.md), and the [least-return Pisano note](../pisano_all_bases_least_return_20261207/README.md). Write S_d(j)=binom(j+d−1,d) for j≥1, and S_d(0)=0. A rank means degree here, not graph valency or the dimension of a smooth sphere.

## 1. Dyadic splitting and 3:2 refinement use the same budget

A slot of rank d has exponent 1/d. To replace it by two ranks a,b while preserving the exponent, the exact rule is

    1/a+1/b=1/d    iff    (a−d)(b−d)=d².

This is a complete two-slot classification: choose a divisor t of d², 1≤t≤d, and take (a,b)=(d+t,d+d²/t). At d=2 these are exactly (4,4) and (3,6). So start with (2,2), keep one rank-2 slot, and either split the other equally or install the unequal pair. The critical triangle triples are (2,3,6),(2,4,4),(3,3,3): for ordered ranks their minimum is 2 or 3; if 3 all must be 3, and if 2 apply the split. Only (2,3,6) is strictly increasing. These three also give the Euclidean angle budgets π/a+π/b+π/c=π. Adding an extra slot preserves the counting budget under splitting but **does not** preserve flat polygon angle sum, which increases by π per new corner.

In the archive, (18,36) is exactly the same unequal (3,6) rule scaled by six, replacing d=12. The balanced alternative is (24,24). The full rank-12 list is

    (13,156), (14,84), (15,60), (16,48), (18,36), (20,30), (21,28), (24,24).

Equivalently when b/a is an integer k, a=d(1+1/k) and b=d(k+1), so k must divide d; that gives all but the nonintegral-ratio examples (20,30),(21,28). The word “same” means one conserved exponent. It does not assert equality of exact sumsets or a smooth sphere theorem.

## 2. The {2,4,8} ladder has a literal binary tree

Successively split the last dyadic slot in half to obtain the budget-complete racks

    (2,2) → (2,4,4) → (2,4,8,8) → (2,4,8,16,16) → ... .

A slot 2^k is a binary address interval of measure 2^(−k). Every finite multiset of such ranks with reciprocal sum 1 can be realized as the leaf depths of a full binary tree: at deepest depth, the leaf count is even after clearing denominators; merge those leaves in pairs, and work upward. Expanding the merges constructs the tree. Conversely every binary split exactly conserves weight. The unpaired distinct ladder (2,4,8) leaves a hole of measure 1/8; increasing the depth only moves the deficit to 2^(−k). Repeating the last rank closes the address budget but says nothing about closing all integer gaps.

This is a constructive counterpart to the old prime sandwich, not an implication between them. At dyadic centers 2,4,8 the flanks (1,3),(3,5),(7,9) mark unit, prime, and prime-power transitions. The [older exact cutoff](../simplex_tournament_mod18_20261205/TWIN-WHEEL-CONDUCTOR-TILING-PRODUCT.md) uses v₃(2^r−(−1)^r)=1+v₃(r). That ceiling concerns a prime cofactor. Here it is a missing **address weight**, and the repair is a duplicated leaf, not a new twin-prime claim.

## 3. Equal exponent, unequal volume and unequal shelves

For a rank list R put σ=Σ 1/d. Count ordered tuples of nonnegative indices whose simplex sum is ≤X, with multiplicity. Then

    A_R(X) =
       [ Π_(d in R) ((d!)^(1/d) Γ(1+1/d)) / Γ(1+σ) ] X^σ
       + O_R(X^(σ−1/max R)).

Proof: for pure powers x^d/d!, the positive-orthant domain is coordinatewise down-closed. Floor and ceiling boxes squeeze its volume between counts of strictly positive and nonnegative lattice tuples. Their difference, the tuples with a zero coordinate, is bounded by the lower-dimensional box counts. Also j^d/d!≤S_d(j)≤(j+d−1)^d/d! for j≥1. The latter only shifts the power chart by a bounded distance in each coordinate; losing the finitely wide coordinate slabs has the same error estimate. Substitute t_d=x_d^d/(d! X) in the exact domain volume and integrate over Σ t_d≤1 to get the Dirichlet/Gamma factor. This formula counts choices, not distinct outputs.

Replacing 12 by (18,36) keeps σ=13/12 on the full ledger (2,3,6,...) but changes the normalization and the raw offset shelf. Rank 12 supplies 13 at its second positive index; neither rank 18 nor 36 can provide 13 by themselves or together. Conversely their shared shelf provides 56=19+37, which is not a rank-12 value. Both replace the old first gap 61, but one uses 61=20+28+13 and the other 61=4+1+19+37. Exact bitset checks: first holes for (2,4,8),(2,4,4),(2,3,6),(2,4,8,8) are 32,14,61,527, respectively. The two boards with σ=13/12 have no holes through two million; this is finite, not an implication from volume. The smooth comparison is precisely the previous dimensional boundary: the rank-12 slot explains the appearance of 12 as an **effective exponent**, not smooth classification.

## 4. Full local control versus provably large absolute gaps

There is an all-prime local law for a *single* prime-power rank d=p^a. The address chart

    f(x)=binom(d x,d)

is an isometry on Z_p and induces a permutation modulo every p^k. For nonnegative x use ordinary binomials, so x≥1 is the physical index j=d(x−1)+1 and x=0 supplies the zero denomination. Factor

    f(x)=x U(x),        U(x)=Π_(i=1..d−1) (d x−i)/(d−i).

After cancelling p^v_p(i) in each denominator and numerator, every factor is a p-adic unit congruent to 1 mod p. The difference of any factor at x,y is divisible by p(x−y); the same holds for the product. Therefore f(x)−f(y)=(x−y)U(x)+y(U(x)−U(y)) has exactly v_p(x−y). The residue maps are injective, thus bijective, and inverses are compatible. More constructively f(x+s p^k)≡f(x)+s p^k mod p^(k+1), so the desired next output digit chooses the next address digit. That is a genuine least-resistance selection law, but only in the p-adic coordinate. The first representatives of the addresses can already require physical heights of order p^(kd).

In particular each of the ranks 2,4,8 individually reaches every dyadic residue, at every depth. Yet their mixed sumset has only O(X^(7/8)) points up to X. On [X,2X], pigeonhole therefore forces a missing interval of length Ω(X^(1/8)) for all sufficiently large X. More generally the first k distinct dyadic ranks have forced gaps Ω_k(X^(2^(−k))) on that interval, even as all dyadic clocks keep passing. This gives a clean structural lesson for Chan–Pak: a compatible digit decoder does not give an absolute selector; real packing and exact target height are independent obligations. The critical rack removes this power-count obstruction but may still miss targets, starting at 527 in (2,4,8,8).

## Check

Run node check.js. It verifies the shelves exactly through 2,000,000 and verifies the modular permutation on 48 combinations of primes, rank powers, and precisions. The proofs do not depend on these finite controls.
