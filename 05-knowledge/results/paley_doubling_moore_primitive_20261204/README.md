# Two different lifts: Paley survival and the primitive Moore matching group

Final overnight follow-up to the [fifth interaction](../fano_fifth_interaction_matrix_triangle_20261204/README.md) and [rectangle gluing](../fano_paley_pencil_rectangles_20261204/README.md). The five-dimensional global interval remains 71–82; there is an explicit lift in every larger dimension. This note proves what two natural recursive rules can do and uses the same distinction between fibres and genuinely independent blocks in the Moore chart.

## 1. A doubling theorem with competing objectives

Let V be binary, with a cyclic orientation on each projective line. Work in V+<e>. Each old 3-space W has eight lifts disjoint from <e>, namely the graphs of linear forms ell in W*. The new 3-spaces through e are in bijection with old 2-spaces. Denote the latter “radial charts.”

In the **plain pullback**, every new line projecting isomorphically to an old line is oriented by its projection. Choose the orientations on the lines through e arbitrarily. All eight graph lifts of W have exactly its old Paley status. No radial chart is good. Hence the good count is exactly eight times the old count.

In the **Cayley–Dickson lift**, start with the signed-basis line product e_u e_v = (-1)^c(u,v)e_(u+v), with every nonzero unit squaring to -1. Use standard doubling (a,b)(c,d)=(ac - conjugate(d)b, da+b conjugate(c)). For a graph lift of an old line the orientation is unchanged for zero restricted form and reversed for each of the three nonzero restricted forms. For example, on a nonzero restricted form use the two points with odd last coordinate; their product changes by reversing the old factor order. Both signs in the Cayley–Dickson scalar formula cancel. A radial chart is the doubling of the old four-basis quaternion subalgebra on that line, so gives an octonion (Paley) Fano orientation. Here one can also check the seven line bits explicitly.

For a graph lift of an old 3-space W with ell≠0, the flipped lines are all six lines whose normal is not ell. Their normals sum to ell. Thus the syndrome on that graph becomes s(W)+ell, also true when ell=0. Exactly **one** of the eight graph lifts is good, even for a previously bad W. Conversely the plain pullback differs from the Cayley–Dickson radial chart on three of its four nonradial lines. Their sum of normals equals the remaining normal, which evaluates to 1 on e. Changing any of the three radial line signs cannot correct this coordinate. This proves the plain-pullback claim too.

In dimension five, Cayley–Dickson always gives 15+35=50 good charts, regardless of the input orientation in dimension four. In dimension four this same count is 1+7=8, attaining the old sharp ceiling. It does **not** recursively preserve the fraction 8/15: the fraction tends to 1/8.

## 2. A line-by-line adaptive rule and an infinite lower bound

Hold the Cayley–Dickson orientation on the radial lines. On each old line L, choose one bit g(L): 0 means pullback on all four graph lifts of L, and 1 means Cayley–Dickson on those lifts. The radial chart above L is good exactly when g(L)=1. For W of dimension 3 let
```
S(W) = XOR_{a in W* nonzero} g(ker a) a.
```
The lift with ell=0 retains syndrome s(W); the lift with ell≠0 has syndrome
```
s(W) + S(W) + g(ker ell) ell.
```
Thus if s=S, all nonzero ell with g(ker ell)=0 are good; otherwise at most one is good, namely ell=s+S if that gate is on. Add the zero form when s=0 and add the radial chart count. A single gate turns on one radial chart, loses six lifts for each old good W containing L, and gains six lifts for each old W whose syndrome names L. This is an exact linear-size score update, not an appeal to a larger search.

With binary point and line labels as before, start at old line mask 0x62fb1f500 and use gate mask 0x88f8c30d. The result has 71 good charts, confirmed by independently counting the Hamiltonian paths on each seven-point chart:
```
new absolute line mask 0x5a11447f220f69346d6202f67cb3131f6150d00
H=171: 84;  H=189: 71.
```
This regenerates the old lower bound with a short gate word. The all-gates benchmark gives 50, the no-gates benchmark 64. Iterating the plain pullback from the 71 witness in dimension five gives a provable lower bound 71*8^(d-5) in every d>=5. In dimension six that is 568 of 1395, verified by the same path DP; its limiting density is 71*168/32^3=1491/4096, about 0.3640. The upper bound remains 82/155 from overlap averaging.

To widen the gate family, allow a separate toggle on each of the four graph lifts of L. For chosen line basis a,b this is a 4-bit phase indexed by ell(a)+2ell(b). The radial chart is good iff the phase mask is 0b1110 or its complement 0b0001. Gauge-normalizing radial line signs costs no generality: independently rephase one of the two points on each radial line other than e. Its only effect on the other lines is to rephase the graph-line bits. So this widened family covers all orientations of the doubled space once the old orientations are also allowed to vary, with the proviso that the zero-restricted phase can alternatively be absorbed into the old board. The one-bit gate grammar is a proper, much smaller subfamily.

## 3. Moore 57: no nontrivial system of matching blocks

**Theorem.** At every root of a putative diameter-two degree-57 Moore graph, the group acting on the 56 leaf slots of a branch by following perfect matchings around closed walks in the branch-index complete graph is transitive and primitive. In particular it is not solvable. This conclusion needs no automorphism of the Moore graph and does not assert that it exists.

Fix a root. There are 57 branches, each with 56 leaves. For distinct branches i,j the direct matching together with the 55 two-matching routes through a third branch gives 56 bijections from i to j. On every fixed leaf of i these reach all 56 leaves of j exactly once: each cross-branch pair is joined by an edge or a unique common-neighbor route. Composing with the inverse of the direct matching gives a transitive family of permutations on i belonging to the closed-walk group. In fact this family is sharply transitive, merely as a set; it need not be a subgroup.

If there were a nontrivial block system on one branch, transport it to each other branch using the direct matching from the chosen base. Every matching then preserves the transported partitions because the discrepancy is a closed-walk permutation. Transitivity implies constant block size m, with q=56/m blocks per branch. The same conclusion holds when one starts with putative matching-invariant partitions of unknown block sizes: the 56 routes from any given point reach all points in any other branch and preserve the size of that point's block.

Let Y be the symmetric 57q-by-57q adjacency on the leaf blocks: diagonal blocks zero, cross blocks the induced permutation matrices. For each pair of distinct branches, every original slot in a specified target block is reached once. At block level the direct and two-step routes therefore count that target block exactly m times. Consequently
```
Y^2+Y = 56 I + m (J_57 - I_57) tensor J_q.
```
The subspace of branch-constant vectors has the adjacency K_57, so has trace zero. Its orthogonal complement has dimension 57(q−1), also with trace zero, and on it Y satisfies (Y−7I)(Y+8I)=0. If its multiplicities are a and b then 7a=8b, so 15 divides 57(q−1), forcing q=1 mod 5. Among positive divisors of 56, only q=1 and q=56 satisfy it. This rules out **all** nontrivial packet quotients, not only powers of two or equally spaced cyclic packets.

A finite solvable primitive permutation group has prime-power degree: a minimal nontrivial normal subgroup is elementary abelian (commutativity follows from solvability and minimality; its prime components and subgroup of elements killed by the prime are characteristic). It is transitive because normal-subgroup orbits form a block system. An abelian faithful transitive subgroup is regular, as a stabilizer at one point would fix every point. Thus the degree equals its prime-power order. Since 56 is not a prime power, the closed-walk group cannot be solvable. In degree 7 the same calculation gives q|6 and q=1 mod 5, so Hoffman–Singleton also has primitive nonsolvable matching transport on its 6 slots. This is a constraint on a proposed recursive grammar, not on the graph's automorphism group.

**Stronger spectral restriction.** Every invariant real subspace E of the 55-dimensional zero-sum slot representation has dimension divisible by five. Transport E to every branch with the matching from the base branch; every other matching maps its source copy of E to its target copy. Consider the actual leaf adjacency B restricted to the sum of these 57 copies. The matched-route identity before any quotient is B^2+B=56I+(J_57-I_57) tensor J_56 in branch coordinates. On the transported zero-sum summands the all-ones blocks vanish. The restricted B has trace zero since its branch-diagonal blocks vanish. If r=dim E, the same multiplicity argument then forces 15|57r, hence 5|r. The statement holds over complex invariant subspaces as well (the quadratic has distinct roots). The block-system argument is the special case E = the zero-sum space of block-constant functions, of dimension q-1.

For example, 56 addresses can be labelled by the 3-subsets of an 8-set, but transports cannot all be induced by permutations of that underlying 8-set. The functions on 3-subsets obtained by summing eight point coefficients with total zero form an invariant 7-dimensional subspace. It is injectively parametrized: comparing triples differing in one point forces all coefficients equal if the function vanishes. The subspace has slot sum zero because each point is in the same number of triples. This exhibits a distinct failure even for a primitive-looking address encoding with no visible packet partition. The [recent group-of-derangements paper](https://www.mdpi.com/2227-7390/14/23/4318) rules out the order-56 regular-group construction using transversals; here solvability is ruled out for the generated group of any order, and the invariant-subspace divisibility also tests nonsolvable groups. This is a different joint spectral obstruction.

## 4. What the overnight comparison actually establishes

The [triangle tensor](https://arxiv.org/abs/1606.04085) carries indices (i,j),(j,k),(k,i). It admits near-n^2 diagonal labels asymptotically by Behrend filtering: locally retain j-i,k-j in an AP-free set of size n^(1-o(1)), and k-i in twice that set. Every surviving triple has common step, and each party's pair identifies it; taking i in the first third gives n^(2-o(1)) triples. A flattening bounds any subrank by n^2. Applying this at n^t, which is the t-th power of the size-n matrix tensor, gives asymptotic subrank n^2, whereas asymptotic rank is n^omega. See also [Kopparty–Moshkovitz–Zuiddam](https://arxiv.org/abs/2002.09472) for the distinction from single-copy subrank. Neither this diagonalization nor the Paley bound yields simultaneous matrix multiplication blocks with exponent 9/4. An actual proof would need a rank-controlled family that preserves independent products across powers.

For Chan–Pak, there is an elementary abstract barrier that makes the independence requirement precise. Across m shared sites let a(S), b(S) be independent endpoint count variables indexed by subsets. The legal splice is sum_S a(S)b([m] minus S). Its bilinear coefficient matrix is a permutation matrix, hence has rank 2^m. Any expression as r products of linear summaries needs r>=2^m over any field; at fixed |S|=k replace 2^m by binomial(m,k). This is not a lower bound for all tournament algorithms: realizable endpoint tables may have additional structure, and subtraction may cancel special terms. It does show why a low-dimensional endpoint-only switch needs a genuine restriction on its visited-set supports, not merely a better rectangular multiplication exponent.

The best next directions are now concrete. In Fano dimension five, find how a saturated pencil's rectangle conditions trade off against the remaining 4-space ceilings, rather than repeating unrestricted random flips. In Moore 57, search only matching constructions whose closed-walk permutations can generate a nonsolvable primitive group, or classify which labelled primitive actions can support the 56 sharply-transitive routes. In Chan–Pak, find a family with complementary visited supports that remains rich enough to prescribe the absolute p or 7p target. None of the three original open problems is closed by this note.
