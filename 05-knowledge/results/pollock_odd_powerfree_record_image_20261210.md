# Odd Pollock records survive cube-free restrictions

Let T(N) be the singular series for five tetrahedra and O(N) for seven octahedra, both in the unrestricted centered-index convention. The cube-free record exponents for four diagonal cubes change because their all-zero critical ball has a deeper cubic recursion. In the odd Pollock problems the opposite happens: **the entire limiting image of (T,O) is unchanged by requiring a cube-free target**. For squarefree targets, the limiting image loses exactly the option of using the upper tetrahedral factor at 2, in the product-set description below. All odd-prime images are unchanged, not merely their individual extrema.

This leads to an exact squarefree record loss: the suprema of T, TO, and T/O on squarefree targets are 31/35 times their unrestricted limiting records. Their infima are unchanged, and both records of O are unchanged. Cube-free targets preserve all these extrema. The mean can still change. These are statements about the local singular-series weights, not about whether a given target is represented.

## Why squarefree targets preserve the joint image at odd primes

Use the [odd local depth formulas](pollock_odd_local_depth_and_extrema_20261210.md) and [joint prime cutoff](pollock_odd_joint_shifted_records_20261210.md). At p≥5 the only way a fully critical box can contribute is for N to agree mod p² with one of its centers. The tetrahedral centers satisfy K_h²=h²/243, h=±1,±3,±5. If 3 is square at p, such a center is a unit: the single candidate h divisible by p would require p=5, and 3 is not a square there. The octahedral centers satisfy L_k²=−2k²/243, k=±1,±3,±5,±7. A center can be nonunit only at p=5,7, and it then has exactly valuation one. At such a prime there are at most two centers with valuation one (k=±p), and none of valuation two.

In particular, for every p≥5 **both** σ_p factors are constant on N∈p²Z_p, equal to their values at zero: no critical box can survive its second-digit test in that ball. Replace any such target by N'=pu with u a unit, choosing u mod p different from the at most two center quotients L_k/p at a prime where they occur. There is an available unit since p≥5. The nonsingular baselines depend only on N mod p and the critical contributions are again all zero. Thus the two readings are exactly unchanged by this replacement. Other p-adic targets already have valuation at most one. At 3 both factors are always 1, so its divisibility is irrelevant. At 2 the factors are

    (T₂,O₂)=(31/32,1) if 4∤N, and (35/32,1) if 4|N.

Cube-free targets can realize both options (choose valuation one or less, or valuation exactly two); squarefree targets can realize only the first.

## Local-to-global image, without independence assumptions within a prime

Let K_odd be the set of pairs obtained as coordinatewise products of the **joint** local images over all odd primes, choosing one local target per prime. This is compact: the local functions are continuous by their exact lift formulas, and the product converges uniformly because the good-prime errors are O(p^(-3/2)). Consequently the unrestricted and cube-free limiting images are both

    diag(31/32,1) K_odd  ∪  diag(35/32,1) K_odd,

and the squarefree limiting image is only the first piece. The two pieces need not be disjoint. The exact record comparisons follow without assuming any shape for K_odd: for T, TO, and T/O the transformation multiplies the real objective by the displayed tetrahedral factor. The higher copy determines the unrestricted suprema and the lower copy the unrestricted infima.

For a proof that each product point is approached, take a finite bank up to y and choose suitable residue classes with the required local precision. With a squarefree or cube-free requirement also ensure that none of these residues is zero modulo p² or p³, respectively, by the local replacement above. The CRT progression can be extended by a finite additional bank with arbitrary power-free residue classes. On a dyadic interval (X,2X], removing integers violating a power-free requirement at any unprescribed prime p>y removes at most

    O(X/(Q y^(r−1)) + X^(1/r))

from a progression of modulus Q, where r=2 or 3. This follows by the CRT per prime (count X/(Qp^r)+1 up to a constant for p≤(2X)^(1/r)), then summation. For fixed bank, choose y large and then X large. The uniform Euler tail is arbitrarily small. For extrema of T, O, TO or T/O one may take y=c log X: the unshifted extrema have mod-p³ readouts, and if an extremizing residue is zero mod p² the replacement above attains the very same pair in a nonzero mod-p² class, already constant at that depth. Take c sufficiently small that Q≪X^δ with δ<1/2. The same proof gives O((log X)^(-1/2)) approach to every stated restricted extremum within each large dyadic interval.

## The limiting means can nevertheless differ

Fix one arity and let σ_p(0) be its p-adic density at zero. For p≥5, σ_p has Haar mean one (normalize the finite counts and average over all targets, then use uniform convergence). Since it is constant on p²Z_p, conditioning the target to avoid p^rZ_p, r∈{2,3}, changes the local mean to

    (1−p^(-r) σ_p(0))/(1−p^(-r)).

For averages over r-free positive integers the finite coordinate restrictions are asymptotically the product of the conditioned Haar laws at these primes. One direct justification is CRT for a finite bank, then the elementary r-free sieve with the same remainder as above; for a fixed bank one can also enlarge the sieve bank first and use the uniform p-adic Euler tail. At 3 no factor changes. At 2 the octahedral mean is always one, while the tetrahedral mean is 31/32 for squarefree integers and 221/224 for cube-free integers (one seventh of the cube-free 2-adic mass has valuation exactly two). Hence for T or O its limiting r-free mean is this 2-factor times the product over p≥5 of the displayed conditional factors. Thus preserving extrema and the whole possible image need not preserve the typical reading.

## Archive cues and the exact scope

The calculation grew from the contrasting [cube-free four-cube law](https://github.com/eliottcassidy2000/math/commit/999cf9e0d72d09f9a02b56ca397fcac979def5f5). It uses the squared critical-value norms to mark **feasible** replacements; merely removing the all-zero digit from a histogram would not identify which other digits preserve both readings. It uses products of joint local pairs; independently choosing two optimizing residues at one prime would give the wrong answer (already at 5). Finally, the CRT and the power-free sieve are needed to realize the admissible markings infinitely often. None of these steps supplies a pointwise positive-integer representation.
