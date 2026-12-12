# The semilinear ternary cross-ratio has a rational elliptic j-disc

Proved December 12, 2026. This is the elliptic readout of the [unramified cubic coefficient twist](fermat_ternary_cross_ratio_semilinear_frobenius_minimal_degree_20261212.md), compared with Nemenyi's distinct untwisted precision law. It is not a claim about analytic absolute shtukas or the Sunrise elliptic family.

Let O_3 be the unramified cubic integers over Z_3, σ their arithmetic Frobenius, and g(t)=1/(1−t). In the residue class t≡2 mod 3 impose σ(t)=g(t). The previous lift theorem gives 3^(a−1) solutions mod 3^a and all lift. Their pure g-orbits have size three at a≥2. Let j(t)=256(t²−t+1)³/[t²(1−t)²], the Legendre elliptic invariant (also obtained directly from the Weierstrass invariants of y²=x(x−1)(x−t)).

**Exact j image and precision.** The map j identifies the twisted g-orbit space with

    j ∈ 1728 + 3^6 (1+3 Z_3).

At finite depth a≥2 it gives a bijection from twisted orbits mod 3^a to this disc mod 3^(a+5). For a≥3 that precision, a+5, is necessary to separate all depth-a orbits by j. An untwisted rational cross ratio t∈2+3Z_3 instead satisfies v_3(j−1728)≥8, so this twisted disc does not meet the untwisted image.

**Elliptic interpretation.** A curve over Q_3 with j in the indicated disc has unramified 2-torsion splitting field of degree exactly three. Arithmetic Frobenius is a 3-cycle on the three nonzero points, so fixes none there and its third power fixes all three. This is independent of the quadratic twist of the curve.

## The exact disc

The elementary factorization

    j(t)−1728 = 64 [(t+1)(t−2)(2t−1)]²/[t²(t−1)²]

distinguishes the three transposition centers. Put t=2+3b. At the second digit of the twisted equation, σ(b)−b=−1 in F_27. Reducing the normalized function J(b)=(j(2+3b)−1728)/3^6 mod 3 gives (b−b³)², hence 1 on this residue orbit. Its derivative mod 3 is 2(b−b³)=2 there. In particular all three factors in the numerator before squaring have valuation exactly 1. In the untwisted case b mod 3 is rational, so one factor has valuation at least 2 and the valuation of j−1728 is at least 8 as claimed.

A chosen second-digit representative b mod 3 cuts the twisted solutions down to one per g-orbit: g(t) changes b to b−1 at this digit, so g cycles the three solutions. The function j is g-invariant, and for exact twisted solutions it is also σ-fixed and thus rational. For b,b' in the chosen residue class the divided difference of J is the unit J'(b) mod 3, so

    v_3(j(t)−j(t')) = v_3(t−t') + 5.

At every subsequent stage the twisted equation allows three lifts. The changes in b after fixing a residue level are exactly a coset of F_3 in the next coefficient; applying the unit divided difference gives three distinct rational J digits. Equivalently at depth a there are 3^(a−2) orbit representatives and exactly 3^(a−2) target residues J≡1 mod 3 at precision a−1, already injective by the unit slope. This proves bijection at finite levels, on the inverse limits, and sharpness (two consecutive lifts of the same depth-(a−1) representative are indistinguishable at j precision a+4). Direct unramified cubic replay with s³−s+1 checked J residues at depths 2,3,4: 1 mod 3, then 1,4,7 mod 9, then every residue 1 mod 3 in mod 27; each with the expected multiplicity three before quotienting.

## Why this is a Frobenius test on elliptic points

The j disc excludes 0 and 1728: j−1728 has valuation 6, whereas 1728 has valuation 3. Thus the automorphisms of the geometric elliptic curve are precisely ±1, both trivial on 2-torsion. Any j in the disc has a Q_3 Weierstrass model, and over the algebraic closure it is isomorphic to the Legendre curve for a recovered t. The six cross ratios are permuted faithfully by reordering the three nonzero 2-torsion points (with the origin fixed); the parameter has no anharmonic stabilizer here, because such a stabilizer yields j=0 or 1728. Galois therefore acts on the three points by the permutation encoded in its action on the recovered t. Inertia fixes the unramified t, while σ(t)=g(t) is a nontrivial 3-cycle. This proves the degree-three 2-torsion field and the fixed-point claim without choosing a rational ordering. Distinct quadratic twists still act through the same 2-torsion representation since −1 is trivial there. No identification of j with the original marked code is made: the labelled Frobenius orbit and the two reduced code choices are deliberately not distinguished by this scalar readout.
