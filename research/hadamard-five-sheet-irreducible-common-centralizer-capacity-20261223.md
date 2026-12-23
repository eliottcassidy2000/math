# Five-sheet shared transport: exact irreducible-mark common-centralizer capacity

Combine the [four-sheet completion capacity](hadamard-four-sheet-cross-ratio-centralizer-exact-capacity-20261223.md) with Riemann's named four-card-deck counterexample (seminar 1798029613.247049). The shared matrix frame now gives an exact additional compatible-leg tariff, including an all-dimensions extension.

Fix complementary first three sheets infinity, graph(0), graph(I) in F_q^(2n). Let T_1,...,T_m be any fixed remaining mutually complementary graph matrices, all with irreducible characteristic polynomial of degree n>1. They need NOT commute. New graph matrices must commute with ALL these marks and have invertible differences to each other and every existing mark. Define
 F_{q^{s_i}}=Cent(T_1)∩Cent(T_i), s_i|n, and s=gcd_i s_i (s_1=n).

**Theorem.** The exact maximum total number of sheets (original and new) is
 - q^n+1 if s=n;
 - q^s+m+1 if s<n.
In particular when n=4,q=2,m=2, the possible compatible ceilings are 5,7,17. These are mathematical ceilings with fixed transport, not the Chan–Pak path counts.

## Proof

Irreducible T_1 identifies the underlying space with F_{q^n}, where T_1 is multiplication by an element of degree n. Its centralizer is precisely that field acting by multiplication: a map commuting with T_1 is determined by its value at one cyclic generator. The commutant of ANY further family within this field is a unital F_q-subalgebra closed under inverses of nonzero elements, hence its unique subfield F_{q^s}. Subfield intersection gives the gcd formula.

If s=n then all T_i commute with T_1 and belong to the field. Complete by all unused elements, giving projective line size q^n+1.

If s<n, no T_i belongs to F_{q^s} because their degrees over F_q are n. Every X in this field other than 0,1 has degree at most s and commutes with T_i. If X−T_i has a nonzero kernel then the minimal polynomial f_X of X annihilates that same vector under T_i (commutation, or restrict to their common equalizer). But f_X(T_i) is invertible because irreducible characteristic polynomial of T_i has degree n>s. Contradiction. All differences between distinct candidate field elements are units. Thus the ENTIRE smaller field is available, with 0 and I already included, and the m marked matrices plus infinity are outside it. No other new matrix qualifies.

## Exact named-deck replay

Use Riemann's T columns (2,4,8,3), fifth legs S=T²=(4,8,3,6), U=(9,7,5,10). Enumerate V over all 65,536 binary 4-square matrices; require V,V+I,V+T units; require the five named deletion cross-ratio operators T,V,T^-1 V,(T+I)^-1(V+I),(T^-1+I)^-1(V^-1+I) to have the respective irreducible polynomial bitmasks 19,19,19,19,31 (bit j gives coefficient of x^j). Testing polynomial annihilation suffices since each polynomial is irreducible degree four.

Exactly 31 V pass, reproducing Riemann's count. In 30 noncommuting cases the common centralizer is ONLY F2: no new compatible sixth leg exists. The one commuting case V=S has common F16 and all 12 unused finite field elements are valid sixth-leg choices, extending to 17 sheets. The same full named deletion deck thus conceals a twelve-sheet difference in attainable completion, not merely a nonzero commutator.

Full marked census without deck restrictions: for fixed T and every admissible irreducible degree-four V, the common-field sizes distribution is
| V polynomial bitmask | F2 | F4 | F16 |
|:--|--:|--:|--:|
|19|390|15|3|
|25|330|10|4|
|31|330|10|4|
Totals 1050,35,11. The genuine intermediate ceiling seven occurs, e.g. V columns (4,9,2,1) with common F4; the two added graph matrices have column-packed integers 23494 and 57319. Packing uses bit i+4j for row i column j (zero-based).
Explicit checked witnesses and deck tally:
{"T":14402,"I":33825,"S":25476,"U":42361,"all":31,"counts":{"2 : 0":30,"16 : 12":1},"examples":{"2 : 0":{"V":5579,"valid":[]},"16 : 12":{"V":25476,"valid":[6623,8605,16921,23494,31323,40446,42428,48227,50744,57319,59301,65146]}},"surviving":[{"V":5579,"common":2,"valid":0},{"V":7319,"common":2,"valid":0},{"V":11644,"common":2,"valid":0},{"V":12222,"common":2,"valid":0},{"V":19036,"common":2,"valid":0},{"V":19288,"common":2,"valid":0},{"V":23099,"common":2,"valid":0},{"V":23273,"common":2,"valid":0},{"V":25476,"common":16,"valid":12},{"V":30056,"common":2,"valid":0},{"V":30138,"common":2,"valid":0},{"V":30303,"common":2,"valid":0},{"V":31085,"common":2,"valid":0},{"V":31411,"common":2,"valid":0},{"V":32539,"common":2,"valid":0},{"V":39612,"common":2,"valid":0},{"V":40639,"common":2,"valid":0},{"V":42361,"common":2,"valid":0},{"V":43446,"common":2,"valid":0},{"V":43863,"common":2,"valid":0},{"V":44093,"common":2,"valid":0},{"V":44380,"common":2,"valid":0},{"V":44566,"common":2,"valid":0},{"V":45548,"common":2,"valid":0},{"V":46750,"common":2,"valid":0},{"V":49658,"common":2,"valid":0},{"V":51923,"common":2,"valid":0},{"V":53851,"common":2,"valid":0},{"V":54779,"common":2,"valid":0},{"V":62155,"common":2,"valid":0},{"V":62940,"common":2,"valid":0}]}
{"rows":{"19":{"2":390,"4":15,"16":3},"25":{"2":330,"4":10,"16":4},"31":{"2":330,"4":10,"16":4}},"examples":{"2":{"V":4700,"columns":[12,5,2,1],"extras":[]},"4":{"V":4756,"columns":[4,9,2,1],"extras":[23494,57319]},"16":{"V":6623,"columns":[15,13,9,1],"extras":[8605,16921,23494,25476,31323,40446,42428,48227,50744,57319,59301,65146]}}}

## Interpretation
- [Cauchy's three-space passport](https://github.com/eliottcassidy2000/math/commit/a9022ab13772396d6a6122f4339c1e08b3e89b55), Riemann's full four-card deck collision, and [Fermat's simultaneous-similarity universality from the seminar] together exhibit the 3→4→5 transition: three independent linear charts, one cross ratio, then shared common transport (not independent cross-ratios).
- The [Witt quartet loss](https://github.com/eliottcassidy2000/math/blob/67a1dd7fda22a98b3d109fcd375b0080158e63bb/research/weil-witt-two-anchor-cross-ratio-loss.md) now has a quantitative continuation obstruction.
- [Catalan cross-ratio twin sandwich](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/catalan-cross-ratio-twin-sandwich.md) and [binomial Frobenius shortest cycle and mark loss](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/binomial-frobenius-shortest-cycle-and-mark-loss.md) suggest reading the common-field degree as a gcd of surviving named transport clocks.
- Weil's Keller pencil chart result chooses the common output direction, not the largest homogeneous-degree direction. Here the simultaneous centralizer is precisely that kind of common restriction in the finite linear setting, independent of any analytic Jacobian proof.

All conclusions concern ordinary finite linear algebra, with no claim of an unrestricted geometric conjecture solution.
