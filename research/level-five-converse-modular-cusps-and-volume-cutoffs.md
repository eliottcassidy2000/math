# Level five: converse orbits, modular cusps, and two volume cutoffs

## The global tournament maximum

Let t(n) count unlabeled tournaments, s(n) their self-converse classes, and p(n)=(t(n)-s(n))/2 the unordered pairs of *distinct* converse classes. Then s(n)/p(n), on its defined domain, has the **unique global maximum 4 at n=5**. If “pairwise converse” instead counts the individual members of pairs, the ratio is halved but the maximizing size is unchanged. For n≤3 there are no distinct pairs; a ratio with zero denominator is not included.

| n | t(n) | s(n) | p(n) |
|---:|---:|---:|---:|
| 4 | 4 | 2 | 1 |
| 5 | 12 | 8 | 2 |
| 6 | 56 | 12 | 22 |
| 7 | 456 | 88 | 184 |
| 8 | 6880 | 176 | 3352 |
| 9 | 191536 | 2752 | 94392 |
| 10 | 9733056 | 8784 | 4862136 |
| 11 | 903753248 | 279968 | 451736640 |

Here is an upper bound that makes this a finite certificate, not an extrapolation of the census. Take a permutation of cycle type λ. On unordered pairs its number of orbits is
`o(λ)=Σ_i floor(λ_i/2)+Σ_{i<j} gcd(λ_i,λ_j)`.
A permutation can preserve a tournament iff its cycles are all odd: an even cycle interchanges its antipodal pair after half a turn. A permutation can reverse every arc iff the nontrivial cycles are all 2 mod 4 and there is at most one fixed point: odd nontrivial cycles contain an odd pair orbit returning each endpoint to itself; even cycles need an odd half-turn to swap the antipodes; two fixed points cannot reverse their arc. These tests suffice: for nonantipodal pairs in one even cycle, the orbit length is the even cycle length, and for pairs in different cycles the least common multiple is even unless both vertices are fixed. For each allowed permutation there are 2^o choices, one per unordered-pair orbit. Ordinary and twisted Burnside both sum 2^o/z(λ) over their respective allowed partitions, with z(λ)=∏_j j^{m_j}m_j!. For the twisted formula, each self-converse orbit contributes n! witnesses (labeled tournament, reversing relabeling), since the reversers form a coset of its automorphism group. This gives the displayed table by integer partition enumeration.

Any reversing permutation has at most floor(n/2) singleton pair-orbits; the other orbits have at least two pairs. Thus o≤floor(n²/4). Since t(n)≥2^{binom(n,2)}/n!, one obtains s(n)/t(n)≤n! 2^{floor(n²/4)-binom(n,2)}. At n=12 the right side is 0.446105…<2/3, and its next-term multiplier (n+1)2^{-floor(n/2)} is below 1 from then on. So no later size ties 5. Direct partition pseudocode: for each partition of n, compute z,o, add n!·2^o/z to the allowed ordinary and/or twisted numerator, and divide both sums by n!.

Sources: [self-converse enumeration](https://users.cecs.anu.edu.au/~bdm/data/digraphs.html); [self-converse tournaments, primary article](https://www.cambridge.org/core/services/aop-cambridge-core/content/view/ED7BC2A1F6FF2D7F31547D771CE69B80/S000843950005743Xa.pdf/div-class-title-self-converse-tournaments-div.pdf); archive [dual Burnside](../07-reflections/lrc-dual-burnside-orbit-round-fix-self-converse-s565.md).

## A shared A5-set, not just two occurrences of 12

Every tournament automorphism group has odd order: a nontrivial involution would reverse a transposed pair. Thus every S5-isomorphism class splits into two A5-orbits. Ordinary Burnside for A5 gives (1024+20·16+24·4)/60=24 orientation classes for even relabeling; twisted Burnside gives 15·64/60=16 fixed classes, since precisely the double transpositions can reverse arcs. Their quotient by the converse involution has four distinct converse pairs and 16 fixed classes. Under ordinary relabeling these become two pairs and eight fixed classes.

For a literal bridge to the level-five modular curve, use the cyclic tournament T on F5 with i→j if j−i is 1 or 2. Its automorphism group is the translation C5: a vertex stabilizer acts faithfully on its in- and out-neighbor pairs, hence has order dividing 4, and oddness forces it to be trivial. The A5-orbit of *this single labeled tournament* therefore has 12 elements. Its converse is represented by i↦−i, a double transposition, which normalizes C5 and induces the nontrivial involution of A5/C5 commuting with left multiplication. The converse pairs in this orbit are the six Sylow-5 subgroups: the map sends a tournament to its automorphism group and has fibers N_{A5}(C5)/C5.

On the modular side PSL2(F5)≅A5 acts transitively on the 12 cusps of X(5), modeled by the 24 nonzero vectors of F5² modulo ±. The stabilizer of a vector class has order 5. Thus after choosing an identification of groups and basepoints with matching stabilizers, the 12 labeled tournaments in either even-relabeling orbit of T are equivariantly the cusps. The map [v]↦[2v] is the same commuting involution: its square is [−v]=[v], and its six pairs are the six projective lines. Equivalently, both 12-point actions resolve each Sylow-5 subgroup into a pair; on the modular side that pair is the two nonzero ±-classes on its fixed line. This is *not* an equivariant identification of the cusps with the set of all 12 unlabeled types.

The level-five subgroup has index 60 in PSL2(Z) and index 120 in SL2(Z). Its image is torsion-free; the open modular curve is a sphere minus 12 points, of Euler characteristic −10. As a normalized (rational group/orbifold) Euler characteristic, −10/120=−1/12=ζ(−1) for SL2(Z); the PSL normalization is −10/60=−1/6. Equivalently one gets these two Euler characteristics from C2 * C3 and its central double cover. The value −1/12 does not come from dividing by the tournament census. The stronger shared object is the level-five homogeneous space with its free involution.

Sources: [level-five icosahedral deck action and genus](https://bicmr.pku.edu.cn/upload/file/2021/20210728/20210728084656_43035.pdf#page=12); [Bernoulli special values](https://dlmf.nist.gov/25.6); archive [60 and the Bernoulli cutoffs](sixty-divisor-totient-bernoulli-symplectic-cutoffs.md).

## Geometry: which denominator actually peaks at five?

* The literal a(n)=π^(n/2)/(n−2)! has a unique peak at n=3 for integer n≥2, since a(n+1)/a(n)=√π/(n−1).
* The unit-ball volumes V(n)=π^(n/2)/Γ(n/2+1) have their unique peak at n=5: V(n+2)/V(n)=2π/(n+2) gives parity maxima at 5 and 6, and V(5)/V(6)=16/(5π)>1.
* In [Kurz, theorem 1](https://arxiv.org/html/2612.18485v1), the maximum hull volume for N cells in dimension d is Σ_j e_j(a)/j!, with balanced nonnegative arm lengths a_i=floor((N−2+i)/d). This gives an actual (d−2)! denominator in the contribution e_(d−2)(a)/(d−2)!, but no π there: these are simplex factors. The balancing law is local: changing two arms (a,b)→(a+1,b−1) changes the hull formula by (b−a−1) Σ_j e_j(other arms)/(j+2)!, because their sum is unchanged. For fixed N, splitting any arm of length ≥2 into two positive arms across an unused axis strictly increases the bound (all old terms persist and new product terms are positive). Thus the first dimensional plateau is d=N−1, and at five cells the hull maximum is 209/24 from d=4 onward, not a dimension-five peak. This offers a geometry test for staircase encodings: independent axes must be distinguished from projections that collapse them, before comparing cutoffs.

## MRB and the Lean source: usable analogies with boundaries

Let M(z)=Σ_{n≥1}(−1)^n(exp(z log(n)/n)−1), so M(1) is [Burns’s MRB constant](https://marvinrayburns.com/ThegeometryV11.pdf). Pair adjacent terms: the derivative with respect to real x of exp(z log(x)/x) is O_K(log x/x²) uniformly for z in a compact set K, so the paired series converges locally uniformly and M is entire. Differentiating its power series at zero gives
`M(z)=Σ_{j≥1} (−1)^{j+1} η^{(j)}(j) z^j/j!`,
the j=1 term interpreted by pairing. In particular M′(0)=γ log 2−(log 2)²/2 by η(s)=(1−2^{1−s})ζ(s). That is a genuine eta/zeta bridge, but the MRB expansion uses derivatives at positive integers, not the value ζ(−1). The real function log(x)/x peaks at e and the integer nth-root terms peak at n=3 (3^2>2^3); this sequence has no corresponding level-five amplitude peak.

The [Lean theorem supplied in the thread](https://github.com/cameronfreer/vc-simpler/blob/main/VCSimpler/FO/DecidableFirstOrderCounterexample.lean#L27-L40) packages a decidable complete theory of infinite simple graphs of extended diameter 3, with countable complete-type spaces over finite variable sets, model completeness, a computable universal–existential axiomatization and a countable-model spectrum of size ℵ₁ but no perfect isomorphism antichain. The useful transfer is an explicit warning: local type information and bounded graph distance do not suffice for global isomorphism classification. It neither classifies finite tournament metagraphs nor proves anything about their asymptotic orbit ratios.

## Next dictionary test

Keep the full labeled orbit and its involution, not just its cardinality. At level five the quotient objects are a six-line geometry, rooted by the corresponding Sylow-5 subgroup. Next ask which tournament restriction maps admit a corresponding equivariant incidence map from a level structure. A natural first obstruction is that the stabilizer C5 is transitive on the five choices of omitted vertex, so no single deletion can be selected equivariantly; the deletion correspondence must retain all five choices. Indeed the pointed orbit is A5 itself (size 60), since the stabilizer of a vertex in C5 is trivial. This gives an exact three-level dictionary: 60 flagged objects → 12 oriented objects → 6 axes, with fibers of sizes 5 and 2.

### The deletion correspondence: a tetrahedron inside the cusp orbit

Fix one of the five labels r, and in the marked orbit take only tournaments with marked label r. The stabilizer A4 of r acts freely and transitively on these 12 marked configurations: it has trivial intersection with C5 and order 12. Deletion of r gives a four-vertex tournament of scores (1,1,2,2), since the original tournament is regular. Such a tournament has trivial automorphism group (its odd-order automorphism group lies in S2×S2). Thus deletion is an A4-equivariant bijection onto one even-relabeling orbit of the four-vertex type: its images already have 12 distinct elements.

Converse fixes the marked coordinate. In A4 coordinates it is right multiplication by the double transposition reversing the reference cyclic tournament and fixing r (use reflection about r in F5). Identify the other four labels with the vertices of a tetrahedron, and pick one directed edge swapped by that reflection. The action of A4 on directed tetrahedron edges is regular, and under this identification converse reverses the direction of the edge. Forgetting direction gives the six tetrahedron edges. This makes the cusp/deletion dictionary concrete: for each fixed deleted label, the cusp involution, the four-vertex tournament converse, and reversal of directed tetrahedron edges are the same A4-set involution. The five choices of label are still related only by the full A5-action, not by an A5-equivariant selection of one.
