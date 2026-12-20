# An elliptic-curve trace is the three-anchor interaction of a Paley tournament

The [December rank-conjecture preprint](https://www.alphaxiv.org/pdf/2612.birch-and-swinnerton-dyer-rank-conjecture) concerns the global equality between the rank of E(Q) and the order of vanishing of its L-function. Here is a finite, exact dictionary for one of the inputs to that L-function. It neither verifies the preprint's proof nor encodes its global rank argument.

Let p≡3 mod 4 be an odd prime of good reduction, and suppose the reduction has an equation E: y²=(x−r₁)(x−r₂)(x−r₃) with distinct roots in F_p. On the same p field elements take the Paley tournament: u→v means χ(v−u)=+1, with χ the quadratic character. The oddness χ(−1)=−1 gives exactly one orientation for distinct vertices. Mark the three root vertices R. For a nonroot vertex x let d_R(x) be the number of arcs pointing from R into x. Then the Hasse–Weil trace is exactly

    a_p = sum_(x outside R) (−1)^d_R(x).

In particular, if H_j counts nonroot vertices with d_R(x)=j, the good Euler factor denominator is

    1 − (H₀−H₁+H₂−H₃) T + p T².

The sign convention matters: a converse tournament negates this trace, since there are three anchors. A nonsquare quadratic twist also negates it. This is an identity on marked finite structures, not an efficiency claim about point counting.

## Proof and the missing interaction

Set s_i(x)=χ(x−r_i) off R. The number of choices of y at x is 1+χ(∏(x−r_i)). Add the point at infinity. At a root the character term is zero. Elsewhere the product of the three signs is (−1)^(3−d_R(x))=−(−1)^d_R(x). Subtracting the point count from p+1 gives the formula.

In fact the full marked neighborhood profile has only *one* Fourier coordinate not specified by p and the internal oriented anchor triple, namely −a_p. For singleton and pair coordinates respectively, the sums over x outside R are

    Σ s_i(x) = −Σ_(j≠i) χ(r_j−r_i),
    Σ s_i(x)s_j(x) = −1 − χ((r_k−r_i)(r_k−r_j)),   {i,j,k}={1,2,3}.

The first identity uses the zero sum of χ. For the second, on x≠r_j the product's character is χ((x−r_i)/(x−r_j)), since the omitted denominator is a square. The fractional-linear map bijects F_p minus r_j with F_p minus 1, so the full sum is −1. Remove the third root to get the formula. The constant profile sum is p−3, and the triple sum is −a_p. Fourier inversion on the three incoming signs therefore says that p, the marked internal orientations, and a_p determine all eight neighborhood counts. Forgetting the exterior marked profile retains the same internal three-vertex view but can erase the entire signed coefficient.

At p=11, mark (0,1,4) or (0,1,5). Both marked triples have the same three forward arcs in the displayed vertex order. The four in-count histograms are respectively (0,5,2,1) and (1,2,5,0), giving traces −4 and +4 and point counts 16 and 8. By the preceding formulas the singleton and pair sums match exactly; the triple sum reverses. The unmarked host tournament is identical. These are two small finite-field test curves, not statements about their global rational rank.

## Scope of the connection

Keeping the roots and the signed three-anchor interaction is essential. The construction handles split cubic reductions at p≡3 mod 4, not all good local factors of a general curve. For p≡1 mod 4 the same character is symmetric, so the natural host is a marked Paley graph rather than a tournament (the point-count identity is unchanged). No single finite reduction is a substitute for the full L-function and the global arithmetic needed on the rank side. The closest repo mechanism is [a missed mixed direction](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/hidden-mixed-direction/README.md): all pairwise reads can agree while the first fully marked interaction distinguishes the objects.
