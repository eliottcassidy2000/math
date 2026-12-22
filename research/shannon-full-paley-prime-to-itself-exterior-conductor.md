# Full Paley(p^p) stabilizer: the missing Frobenius factor of the exterior decoder

This closes the p-divisible-index case proposed after the [free-action denominator theorem](https://github.com/eliottcassidy2000/math/commit/65270fee67d276e9812ea0f1a943aa722c777fb4). For p congruent 3 mod 4, let T be the Paley tournament on F_(p^p) and G its full automorphism group. The [Carlitz–McConnel finite-field permutation theorem (Bruen–Levinger proof, Thm 1)](https://doi.org/10.4153/CJM-1973-113-4) identifies G as square-multiplier affine semilinear maps. Let n=p^p, 1<=k<n, and b=v_p(k). With the augmented exterior complex and scalar retraction ideal as in the earlier theorem, over ANY commutative ring R,

    I(G,k) = p^(p-max(0,b-1)) R.

This is one extra p factor compared with free translations in each p-divisible exterior degree. In particular the full Paley(27) stabilizer costs 27 in all degrees not divisible by 9, and 9 in degrees 9 and 18. The translation subgroup costs 27,9,3 according to whether the degree is divisible by 3 or 9. Paley(125) has extension degree 3, prime to 5, so its full stabilizer retains the free translation costs 125,25,5.

## Upper bound

The translation subgroup A of order n acts freely, with exact ideal p^(p-b)R. Its index in G is p*(n-1)/2. Coset averaging attains p^(p-b+1)*(n-1)/2. The invariant full-vertex wedge gives scalar n. Their gcd realizes p^min(p,p-b+1) over any R.

## Lower bound: retain one fixed line inside a named subset

Restrict any G-equivariant c-retraction to the Sylow P=A ⋊ <F>, F(x)=x^p generating field automorphisms of order p; |P|=p^(p+1). This suffices for the lower bound. Every point stabilizer has order p, and its fixed set is exactly the affine line x+F_p. Indeed the point stabilizer is conjugate by translation to <F>.

For a k-subset S let d(S) be the diagonal entry of its oriented basis wedge in the c-retraction. It is constant on P-orbits regardless of orientation sign. As P is transitive on vertices, the size of any orbit of k-subsets is divisible by p^(p-b) (count incidences of subsets with vertices; n divides k times the orbit size). Hence when b=0 the trace immediately gives c∈nR since binom(n−1,k) is prime to p.

Now let b>=1. To strengthen the trace by one p it suffices to inspect an orbit of MINIMAL possible p-power length p^(p-b). Its setwise stabilizer H≤P has order p^(b+1). The H-orbits on S have sizes either p^b (point stabilizer order p) or p^(b+1) (point stabilizer trivial), so because v_p(|S|)=b, there must be a vertex a in S whose entire P-point-stabilizer K=P_a is contained in H. H cannot be contained in A because it contains K. Consequently W=H∩A is an F-invariant translation subspace of dimension b≥1: the linear part of H surjects to <F>, and its conjugation action on translations is F or a generating power.

The operator F on the additive F_p-vector space of dimension p is unipotent with a single Jordan block. Indeed (F−1)^p=0 and ker(F−1)=F_p has dimension one. Every nonzero F-invariant subspace meets, and hence contains, that one-dimensional fixed line. Thus F_p⊆W. Because H stabilizes S and a∈S, the whole affine line a+F_p lies in S. This is exactly the fixed set of K. All vertices outside S form free K-orbits of size p.

Read the coefficient of the oriented (k−1)-wedge S minus a in ∂P(S)=0 (here P(S) denotes the retraction applied to the wedge, not the Sylow group). It is, up to sign, d(S) plus the signed sum of coefficients for wedges replacing a by a vertex outside S. The stabilizer K fixes a and permutes S minus a, with determinant +1 since its order is odd (equivariance suffices to match the oriented signs). Its orbits among the outside vertices all have length p, and the signed contribution is constant along each orbit. Hence d(S)∈pR.

Every minimal subset orbit therefore contributes a multiple of p^(p-b+1) to the trace; every longer orbit has that divisibility already. The trace of the c-retraction is c*binom(n−1,k), and the binomial is prime to p. Bezout forces c∈p^(p-b+1)R. This matches the upper bound for b>=1, completing the proof.

## Structural lessons

- The extra field automorphism really obstructs a decoder, even though the marked regular translation subgroup sees all vertices and has a strictly cheaper lift. Degree three on Paley(27) is an explicit exact distinction: 9 for translations, 27 for the whole tournament.
- The obstruction is localized: a minimal orbit in the trace contains an affine fixed line, and reading that one protected coefficient forces the extra p. Neither an aggregate orbit count nor a naive average alone gives the lower bound.
- The proof generalizes the independent-versus-diagonal marked-orbit comparison. It remains a finite exterior semilinear calculation, not a construction of absolute shtuka. For extension degrees with higher p-adic valuation, point stabilizers have a hierarchy of fixed subfields; the named fixed-line step suggests a deeper conductor filtration.
