# E8 rooted 63-register: explicit F8 tangent spread and tournament 35/28 split

2026-12-23. Extends the [actual E8 slope group 2.A9 with root stabilizer PΓL2(8)](https://github.com/eliottcassidy2000/math/commit/7fba36761771e51ad8a3464484b7a9b401cf2740). The new statement identifies its rooted local transport with a marked 63-point symplectic carrier, and distinguishes the historical 70 tournament-score roots from the other roots.

## Rooted polar graph

In E8 modulo 2E8 the form q(v)=||v||²/2 mod2 has nondegenerate polar form b(v,w)=<v,w> mod2 (E8 unimodular). Its 120 anisotropic points are precisely the 120 antipodal root pairs: no two pairs can coincide modulo 2, since if u−v=2l for roots and l≠0 then ||u−v||²≥8, equal only for u=−v. There are 120 anisotropic points by the plus-type quadratic count; alternatively, the explicit 240-root set supplies 120 distinct points, and the rooted argument below counts exactly the needed 63 neighboring pairs without needing the global count.

Fix one root u. Its 126 orthogonal roots yield 63 antipodal pairs. In the symplectic quotient W=u^perp/<u> over F2, dimension six, each nonzero coset has exactly one anisotropic lift because q(u)=1 and b(u,v)=0. The orthogonal root pairs give precisely those 63 cosets: injectivity holds since two orthogonal root classes differing by u would have opposite q. Two distinct neighbor pairs are orthogonal when their binary bilinear pairing vanishes (integer inner products of distinct root pairs lie in −1,0,1). Thus the rooted graph is the nonzero-vector orthogonality graph of a six-dimensional symplectic space:

    (v,k,lambda,mu)=(63,30,13,15).

A nonzero vector has 32 orthogonal vectors including zero and itself. Two distinct nonzero vectors have a 16-point common orthogonal space; remove zero and, in the adjacent case, both vertices. This proves the parameter law exactly.

## The concrete projective semilinear coordinates

The root stabilizer H=PΓL2(8) acts transitively on all 63 pairs. Its coordinate action can be identified with F8² minus zero, not just matched by a count.

Use the previous exact paired permutation replay, where H fixes root0=(−2,−2,0,...,0) in scaled coordinates. The pair of root1=(−2,+2,0,...,0) has stabilizer order 24 in H. In the nine-name labeling after swapping 7 and 8 (so names are F8∪{∞}), that subgroup fixes exactly the projective point 0. Conjugate 0 to infinity by inversion; the 24 maps become x↦a x^(2^r)+b, with b arbitrary in F8 and (a,r)=(1,0),(2,1),(3,2), bit labels in F2[x]/(x³+x+1). These are exactly the stabilizer of nonzero semilinear tangent velocity 2 at infinity: the action is u↦a^(-1)u^(2^r). This check explicitly distinguishes the field automorphism's semilinear action from a formal derivative of a p-th power polynomial.

Returning to the original chart, root1 corresponds to tangent velocity 2 at 0. For a semilinear fractional map

    x↦(a x^(2^r)+b)/(c x^(2^r)+d), Δ=ad+bc ≠0,

the image label of that pair is (x,u), with x=b/d and u=Δ·2^(2^r)/d² when d≠0; if d=0, x=∞ and use b² in the denominator (local coordinate reciprocal). Transport by the 1512 actual root stabilizer elements gives a well-defined bijection from 63 projective root pairs to 9 base points each with 7 nonzero tangent velocities. The stabilizer equality above explains why every one of these 63 labels is reached.

All 1953 unordered pair comparisons passed. The exact result is:

    same base x=y: always orthogonal (189 pairs);
    distinct finite bases: orthogonal iff Tr_F8/F2((x+y)²/(uv))=0;
    one base infinity: orthogonal iff Tr_F8/F2(1/(uv))=0.

Indeed for distinct bases the invariant z=uv/(x+y)² (or uv when one is infinity) takes each of seven nonzero F8 values exactly 252 times. Orthogonality occurs precisely at z∈{3,5,7}, which have trace(z^(-1))=0. This is an exhaustive exact translation, not a statistical correlation.

Define vector coordinates

    (x,u)↦(x/sqrt(u),1/sqrt(u)) for x finite,
    (∞,u)↦(1/sqrt(u),0).

The trace determinant pairing on F8² is exactly the above orthogonality criterion because trace is invariant under squaring. A bijection preserving this binary nondegenerate form preserves addition: pair the difference of the proposed sum with every vector and use nondegeneracy. Thus the actual rooted quotient W is symplectically identified with F8².

The nine sets of seven tangent velocities are a Desarguesian Lagrangian spread of W. Each root pair has six orthogonal neighbors on its own tangent fiber and exactly three on each of the eight other fibers. This is a 63=9·7 carrier with a concrete field-valued label and actual 1/3/7 comparison, not a Moore graph or Collatz orbit statement.

## 70 tournament-score roots give a different 35/28 decomposition

Take instead u=(1/2,...,1/2), a root in E8. Its orthogonal roots consist exactly of:
- 70 half roots with four coordinates +1/2 and four −1/2: the score-realizable near-regular tournament shell in THM-868;
- 56 integer roots ±(e_i−e_j).

Pass to antipodes: 35 score directions and 28 integer directions. Both are in the same 63-point symplectic graph, but give a marked quadratic decomposition distinct from the nine tangent fibers.

Identify the 63 vertices with nonzero even binary subsets of eight coordinates modulo complement: integer direction e_i−e_j maps to {i,j}, half root maps to its four negative indices. Binary intersection parity is the actual inner-product parity: for two half roots it follows from their Hamming difference; for half/integer it tests whether signs at i,j agree; for two integer directions it is shared coordinate parity. Thus q'(A)=|A|/2 mod2 (well-defined modulo complement) is a quadratic refinement with 35 nonzero singular points (score directions) and 28 nonsingular points (integer directions).

The induced score graph has parameters (35,18,9,9): vertices are complementary pairs of 4-subsets, adjacent iff intersection size two. For fixed 4-subset there are binom(4,2)^2/2=18 neighbors. For a pair with intersection size a=1 or2 (replace a=3 by complements), common neighbors are

    1/2 Σ_j binom(a,j)^2 binom(4−a,2−j)^2 = 9

in both cases. The 28 integer vertices induce disjointness of 2-subsets, parameters (28,15,6,10). Each score vertex is adjacent to 12 integer vertices (within either block), and each integer vertex has 15 score neighbors. Therefore the equitable quotient is [[18,12],[15,15]], eigenvalues 30 and 3. The score graph is the plus-type quadratic section (Klein quadric point set) of the symplectic graph, rather than an intrinsic orbit of the E8 slope stabilizer. In fact conjugating the root to the earlier root0 transports its stabilizer, which is transitive on all 63 points. The two natural decompositions 9×7 and 35+28 must both retain their marks.

## Exact replay summary

Rebuild 240 root permutations and the paired stabilizer chain as in the preceding note. Generate all 1512 elements of H using the root-fixing strong generators. For each g record (a) the image of pair ±root1 and (b) the fractional-linear name permutation after (7 8) conjugation. Enumerate a,b,c,d in F8, with determinant nonzero, and r=0,1,2; match the permutation, compute its tangent image above. The tangent labels agree whenever the same root pair recurs. All 63 labels are distinct. For each of 1953 unordered pairs evaluate both the actual root dot product and trace determinant criterion. Distinct-base histogram (z=1..7) of (nonorthogonal,orthogonal) counts is

    (252,0),(252,0),(0,252),(252,0),(0,252),(252,0),(0,252).

This gives a compact reproducible exact check of the actual geometric dictionary.

## Historical bridges

- [November first-25 target returns](https://github.com/eliottcassidy2000/math/blob/0e4901299653f90086ca87b027188b6b38f3ea38/05-knowledge/results/first25_spread_target_returns_20261116/README.md) has the analogous 15=5·3 symplectic spread; the new E8 root is literally the next F8 line geometry, not a numerical extrapolation.
- [December noisy Tate parity/Klein Hamming monitor](https://github.com/eliottcassidy2000/math/blob/0e4901299653f90086ca87b027188b6b38f3ea38/research/tate_rank_one_noisy_fixed_parities_klein_hamming_20261214.md): the 35-point quadratic section inside 63 directions is a real mark, now selected by the tournament score shell.
- [October black-descent trace-symplectic spread](https://github.com/eliottcassidy2000/math/blob/0e4901299653f90086ca87b027188b6b38f3ea38/05-knowledge/results/black_descent_20261020c/README.md): actual field trace rather than a degree-two Moore analogy; we retain the phase within each of nine fibers.

This also compares the peer 48-site eighth-chart PGL2(7) projective transport and the Fano E8 ten-bank. Neither 63-site graph nor this quadratic section proves Collatz, A000568 recursion, or absolute shtuka existence.
