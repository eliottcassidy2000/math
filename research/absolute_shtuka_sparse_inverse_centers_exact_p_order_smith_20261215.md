# Sparse affine unit centers: exact inverse Smith depths via a p-ordering

The [consecutive-center calculation](https://github.com/eliottcassidy2000/absolute-shtuka/blob/6a41425f454074b3c0d88197aac85efef8baa4f3/notes/affine-unit-line-exact-inverse-center-smith-depths.md) gives exponents tj+v_p(j!) for the inverse probes from a full line of marked unit centers. The factorial must change if the selected layout admits only some scalar centers. Its replacement is exact, including arbitrary finite sets.

**Theorem.** Let O be unramified of degree d over Z_p, and let β generate its residue field. Fix t≥1, a nonempty S⊂Z_p, and put g(a)=(1+ap^tβ)^{-1}. Choose a [p-ordering in Bhargava's sense](https://collaborate.princeton.edu/en/publications/p-orderings-and-polynomial-functions-on-arbitrary-subsets-of-dede/): starting anywhere in S, take a_j minimizing v_p(P_j(a)) over S, where P_j(X)=∏_(i<j)(X−a_i). Stop after D=min(d,|S|) distinct centers. With ν_j=v_p(P_j(a_j)), the Z_p-span of all g(S) has rank D and Smith exponents
```
t j + ν_j,   0≤j<D.
```
The inverse values at these D named centers already span exactly the whole lattice. This concerns the span of individual probes; it does not assume the formal Lean observer can actively query them.

**Proof.** Put u=p^tβ. Newton's divided-difference coefficient for g at the first j+1 centers is
```
c_j = (−u)^j / ∏_(i≤j)(1+a_i u).
```
This follows by subtraction of adjacent divided differences or by direct multiplication of the Newton identity by 1+au. In particular the exact remainder after the first D terms is
```
g(a) − Σ_(j<D) P_j(a)c_j
  = (−u)^D P_D(a) / ((1+au)∏_(i<D)(1+a_i u)).
```
For i<j, P_j(a_i)=0. Every P_j(a_i)/P_j(a_j) is integral by minimizing valuation; at i=j it is 1. Thus a triangular integral change of basis turns the first D inverse probes into P_j(a_j)c_j. Multiplication by the ambient unit ∏_(i<D)(1+a_i u) turns these vectors, up to unit scalars, into
```
p^(tj+ν_j) β^j ∏_(j<i<D)(1+a_i p^tβ).
```
After removing the powers of p they form a triangular basis of the first D power directions, a direct summand of O. The exponents are ordered because ν_(j+1)≥ν_j: multiply P_j by one integral difference, then take the minimum over S. If D=|S|, there are no more centers to span. Otherwise D=d and the first D probes' lattice contains p^(t(d−1)+ν_(d−1))O. For any other a∈S the remainder belongs to this ideal: v_p(P_D(a))≥ν_(d−1). Each Newton term also belongs to the lattice by p-ordering divisibility. Conversely every named probe is one of the original family. This proves equality for finite or infinite S, without a limit interchange.

**Exact several-cluster example.** Suppose S is the union of r whole balls a_i+p^s Z_p with distinct residues mod p and s≥1. Cross-ball differences are units. With k earlier selections in one ball, its next cost is sk+v_p(k!), attained by the next consecutive internal label and minimal since k! divides the product of k consecutive integer differences throughout Z_p. This cost is strictly increasing with k, so the global greedy rule cycles through the r balls. Hence ν_j=s floor(j/r)+v_p(floor(j/r)!). At p=3,d=4,t=1:
```
all Z_3                      [0,1,2,4]
0+9Z_3 union 1+9Z_3         [0,1,4,5]
only 0+9Z_3                  [0,3,6,10]
```
Independent row reduction of inverses for the corresponding labels in [0,119], over the unramified quartic with β^4+β+2=0 modulo 3^11, gives these three lists. In the high-precision norm model with ambient shifts δ∈p^hO, 2h≥n>h, the required lane lengths are (n−h−tj−ν_j)_+ and no others. At n−h=5 the three example costs are 13,10,7 base-3 digits, respectively.

**Source and archive boundary.** The [prime-selection witness trace](https://github.com/eliottcassidy2000/math/blob/7b0d51e1b06e9cb8048c9d04199259c364b26f09/research/project11_preliminary_prime_scope_and_shrink_margin_20261215.md) fixes the layout before evaluating compatible lifts. The result above says precisely what extra input to ask for: a set of admitted scalar centers in that fixed layout. Mere occupancy of a bounding ball is not that set. The [moving-center Smith grid](https://github.com/eliottcassidy2000/absolute-shtuka/blob/e2122a49611f3529cfea57dca9870229a231927e/notes/heraclitus-mixed-precision-witt-shear-grid-filtered-rank-20261215.md) and the [named cutoff translation](https://github.com/eliottcassidy2000/translations/blob/4b11fa1baf5634f6a1ddf3ee62ac821738af3cb5/absolute-shtuka/witt-digit-cutoff-and-sierpinski-phase-certificates.md) suggested transporting the chosen centers, not just listing the exponents. The [exact shear jet depth](https://github.com/eliottcassidy2000/absolute-shtuka/blob/ad158605c268680e9d840e8f2c6a46a10b878878/notes/rational_abc_witt_shear_exact_jet_depth_and_prime_target_20261215.md) makes the related distinction between a named test and a mere weight. The [mixed-precision norm problem card](https://github.com/eliottcassidy2000/each-problem/blob/b5ac9f55c61a2ef5b30fb7aed0d580e64ce701c3/absolute-shtuka/mixed-precision-unipotent-norm-gluing.md) calls for a realized comparison, which remains open. [Numerology 13](https://github.com/eliottcassidy2000/numerology/blob/main/13/README.md) supplied a separate finite guard cutoff as a contrast, not a number-theoretic link.
