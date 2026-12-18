# No bounded finite extension recovers the geometric Witt corner saving

Fix an odd prime p, put e=2p−2 and Λ=lcm(1,...,e), and write N=p^a.
The marked element is x^(N−p)y^(N−p) in K[x,y]/(x^N,y^N).
The geometric minimum dimension is (N−p+1)^2−(p−2)^2.
[Riemann](https://github.com/eliottcassidy2000/math/blob/2f3786d96a98025fa994b452065cc029dba310cd/research/witt-two-coordinate-corner-sharp-syzygy-bound.md)
gives the syzygy formula and [Neményi](https://github.com/eliottcassidy2000/abstract-structures/blob/d055e36a125e7bfbdb4d516fc09811b6fe96ef00/abstract-concepts/witt-corner-prime-field-no-compression-frobenius-residue.md)
rules out every saving in the class a≡1 mod Λ over the prime field.
The same cutoff can defeat **all** extensions of bounded degree, not
just any one preselected coefficient field.

**Period theorem.** Over F_(p^b), the optimal saving from the monomial
dimension is periodic as a function of a≥2, with period dividing bΛ.
In fact the low-degree relation space is unchanged for every particular
degree-e marked form, not just after optimizing over forms.

**Uniform obstruction.** For each B≥1, if a≥2 and
```
a ≡ 1 mod Λ·lcm(1,...,B),
```
the optimum over *every* F_(p^b), 1≤b≤B, is the full monomial dimension.
Thus the least extension degree attaining the geometric optimum is
unbounded as a varies. It is at least a positive constant times log a
along an infinite sequence of explicit cutoffs. For example at p=5,
Λ=840 and a=10081, all extensions of degree at most four lose the
entire nine-dimensional geometric saving.

## Why all low jets transfer

Fix K=F_(p^b), a homogeneous g of degree e with nonzero middle
coefficient, and put S_j(a)={(A,B): g divides A x^(p^a)+B y^(p^a)},
where A and B have common degree 0≤j≤p−2. Divide their common gcd
D out and put h=g/gcd(g,D). If the primitive pair has degree zero,
its expression is a pure p^a-th power of a line over the closure;
h has degree ≥e−j≥p. This would force the middle coefficient of g
to vanish, so this case never gives a relation.

Otherwise, the primitive pair U,V has positive degree u<p. At any
root z of h, expand in one of the two ordinary affine charts. Below
order p in the local coordinate, the primitive expression is a
polynomial of degree at most u obtained by substituting the constant
z^(p^a) for the Frobenius-powered coordinate. This polynomial is not
identically zero, since U and V are coprime and have positive degree.
Thus any root multiplicity in a relation is <p. Each residue degree
over K is l≤e, and z is defined over F_(p^(bl)). If a≡a' mod bΛ,
then z^(p^a)=z^(p^a'), so both primitive expressions have identical
jets through order p−1. Hence a relation at one cutoff is a relation
at the other, and conversely. This transfers the actual spaces
S_j, not merely the existence of a root set.

For a≥2 these are exactly the low-degree kernel spaces that enter
the rank formula in the cited syzygy calculation. A lower-degree
leading part cannot beat the monomial box. The formula sums the
dimensions of the S_j with the same multiplicities for all a≥2,
giving periodicity. Transfer to a'=1 is also valid at the level of
relations. But A x^p+B y^p is nonzero (its two monomial supports
are disjoint), has degree ≤e, and has zero middle coefficient.
It cannot be a multiple of g. Thus no S_j is nonzero in the asserted
congruence class even after any of the indicated extensions.

## Size of the extension obstruction

Choose B=2^t and a_B=1+Λ·lcm(1,...,B). The elementary inequality
lcm(1,...,2n) divides lcm(1,...,n) times binom(2n,n): if a prime
power first enters the lcm at p^k in (n,2n], its binomial valuation
gains at least one at the k-th floor term. Iterating gives
lcm(1,...,B)<4^B. Therefore b_min(a_B)>B>
log((a_B−1)/Λ)/log 4. The minimum b is finite: over F_(p^a)
one can select e distinct rational projective points with a nonzero
middle coefficient using the subset argument of the geometric
proof, and the resulting form divides x^N y−xy^N.

## Archive crosswalk

The [ramified Frobenius card](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/ramified-frobenius/README.md)
separates a visible local invariant from its splitting.
[March Witt necklaces](https://github.com/eliottcassidy2000/math/blob/56030c366ed557b628ca44438ad618a329b04992/04-computation/witt_necklace_s90at.py)
group words by primitive return length; here the analogous bound is
the length of each root's Frobenius orbit, not the nominal cutoff.
[September's Zsigmondy lane](https://github.com/eliottcassidy2000/math/blob/bd80e3aaf946bd80d01e388fe3c5c4ef412a12f8/05-knowledge/results/collatz_mod6_20260917_zsigmondy_triad.md)
keeps divisibility and exact period distinct; this proof needs
divisibility of the exponent difference by all candidate orbit
lengths, not a single primitive divisor.
The [old Erdős–Straus splitting experiment](https://github.com/eliottcassidy2000/math/blob/38853da6ebc723146174b8b8e33ae59b893c0653/04-computation/erdos_straus_chebotarev_s90cr.py)
illustrates where this does not transfer: a field splitting test
does not supply every needed integer identity or any prime-gap
assertion. These results concern the ambient corner quotient,
not a bounded Lean witness, the absolute comparison, or Gilbreath.
