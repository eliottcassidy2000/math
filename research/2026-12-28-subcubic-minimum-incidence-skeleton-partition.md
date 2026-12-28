# Exact skeleton partition function for minimum subcubic odd-cycle incidence carriers

2026-12-28. Follow-up to the triangle-free subcubic minimum size 3|V|−|E|−ν, where ν is the matching number of the subgraph induced by vertices of full degree≤2 (except isolated K2 components, which cost four sites). Here a **named incidence profile** records the intersection multiplicity on every conflict edge and the number of private sites at each named cycle. Sites themselves are unlabeled; completions to tournaments and cyclic orderings are additional data. We count these profiles, not unmarked tournament classes or every selected directed cycle orientation.

## 1. Complete tightness constraints and realizability

For every conflict edge e let x_e=m_e−1≥0 count shared sites above the first one. Since G is triangle-free, a physical site is in at most two selected cycles. Write cap_v=3−deg(v), s_v=Σ_{e∋v}x_e, h_v=max(0,s_v−cap_v). For a selected cycle of odd length ℓ_v, ℓ_v−3 is a nonnegative even integer and bounds h_v. Starting with these overlap extras, remove extras one at a time at overloaded vertices to obtain a feasible triangle extras bank; at most Σh_v removals suffice. Feasible extras coincide with a matching in the induced low-degree graph, because degree three has capacity zero, degree two capacity one, and degree-one pairs are excluded. Therefore
\[
\sum x_e-\sum(\ell_v-3)\le \nu.
\]

At equality, ℓ_v−3=h_v for every v, and no edge with x_e>0 can have two overloaded endpoints: such a removal would help both, giving a strictly larger residual matching than ν. It follows that x_e∈{0,1,2}; a short end has cap≤2. Long vertices have positive even h_v, and every positive extra edge from a long vertex goes to a short one. The residual equality condition is exactly
\[
R(x):=\sum_e x_e-\sum_v h_v=\nu.
\]
Conversely every x assignment satisfying these parity, adjacency and equality constraints gives a minimum profile, with cycle length 3+h_v and private count max(0,cap_v−s_v). In particular the previous length cap follows: long leaves impossible; degree two needs an incident leaf for any overflow (maximum length five), cubic length at most nine.

These profiles are physically realizable in a tournament. Allocate disjoint shared-site blocks of size 1+x_e and private sites per vertex. In each cycle, concatenate its distinct incident blocks and private sites in cyclic order. Choose the same linear ordering inside every shared block for its two cycles. All specified arcs agree: consecutive pairs inside a shared block have the same direction; a closure inside a block occurs only for a short leaf whose entire triangle is the block, and the other cycle has a proper block, so that closure does not oppose a prescribed arc. Two identical full blocks of two selected triangles would require a K2 component, excluded. Fill all remaining tournament arcs arbitrarily. Extra cycles not selected are irrelevant to the induced conflict graph on the named cycles.

## 2. Compress the low-degree paths

Separate connected components containing a cubic vertex from pure paths and cycles. In a cubic-containing component, remove all degree-three vertices. The resulting low-degree components are paths (including isolated sites). They are either **links** between cubic vertices with k interior degree-two vertices, or **legs** between a cubic vertex and a leaf with k low-degree vertices including that leaf. A link can loop back to the same cubic vertex using two distinct incidences. Direct cubic-cubic edges are k=0 links.

At a cubic vertex, cap=0; the incident extras must sum to an even integer, namely its h. In R(x), these boundary extras cancel exactly against h. Each path must therefore contribute independently its own matching number floor(k/2), since it cannot exceed that bound after deleting the consumed boundary vertices. This last equality is what eliminates the nonoptimal local states.

**Link transfer table**, k low-degree sites, boundary extras a,b∈{0,1}:
* k even (including 0): only (0,0) is possible at optimum, weight 1.
* k=2r+1 odd: (0,0) has weight r+1, (1,0) and (0,1) each weight 1, (1,1) weight 0.

Proof: no internal vertex can be long (it has no leaf neighbor). Positive boundary extras consume the end vertices for interior matching. For even k the full path needs a perfect matching, so no consumed end is allowed; for odd k at most one end can be consumed, and the remaining even chain then has unique perfect matching. With neither end consumed the odd path has r+1 maximum matchings, parametrized by the odd position of its unmatched vertex. Direct cubic-cubic extra is zero by the overload adjacency condition. At k=1 both active is impossible already by cap one.

**Leg transfer table**, k counting the leaf:
* k=1: a=0,1,2 each weight 1. Thus total even weight 2 and odd weight 1.
* k even≥2: a=0 weight 1, every other state zero.
* k=2r+1 odd≥3: a=0 weight r+2, a=1 weight 1, a=2 zero.

For k≥2, the first low-degree vertex cannot accept two extras: an active cubic endpoint is long and its positive extra must go to a short degree-two vertex. The only possible long degree-two vertex in the leg is the penultimate one adjacent to its leaf. Its extras then equal (1,2) on the preceding and leaf edges, with zero at the edge before these; it contributes one net unit on the final three sites. This is feasible at maximum size only when the earlier unconsumed path has even size. With odd k and a=0 it adds exactly one profile (preceding perfect matching), hence r+2. With even k it would lose a matching unit; with odd k and a=1 it also loses a unit. In the latter case the unique perfect matching on the remaining even tail is required. If k even and a=1, consuming the first vertex loses a matching unit even before any long-cycle repair. These statements also handle k=2 (a pentagon there would need a positive extra to its already overloaded cubic neighbor, impossible).

Multiply these link and leg transfer weights over the compressed graph and sum over boundary extras satisfying even incident sum at EACH cubic vertex. This is exact for all triangle-free subcubic graphs, including irregular lengths, multiple skeleton links, and loops (subject to the original graph being simple and triangle-free).

## 3. Closed parity-partition formula

For a cubic-containing component let C be its set of cubic vertices, and use a sign ε_v=±1 at each vertex. The even-sum filter is (1+(-1)^sum)/2. Thus the exact count is
\[
\frac1{2^{|C|}}\sum_{\epsilon\in\{\pm1\}^C}
\prod_{\substack{\text{odd links }uv\\k=2r+1}}(r+1+\epsilon_u+\epsilon_v)
\prod_{\substack{\text{odd legs at }v\\k=2r+1\ge3}}(r+2+\epsilon_v)
\prod_{\text{one-site legs at }v}(2+\epsilon_v).
\]
Even links and even legs contribute 1. For a loop use ε_u=ε_v twice, as the two incidences remain distinct. The one-site leg's even assignments 0 and 2 both contribute 1, explaining its factor. The expression can be evaluated directly or by a tree-decomposition of the cubic skeleton; individual signed summands need not be nonnegative, but the original transfer sum counts actual profiles. With no degree-two sites or leaves in a cubic component, the answer reduces to 1.

For components without cubic vertices:
* Isolated vertex: 1 profile (one triangle). K2: 1 profile at size 4 (two triangles sharing two sites).
* Path P_k, k≥3: one profile if k even; (k+1)/2+2 if k odd. Besides the odd-path maximum matchings, there are two possible single long-end profiles, using the final/initial three vertices. Both ends cannot be long in a minimum. This agrees with the [decorated-matching path count](https://github.com/eliottcassidy2000/math/commit/2bce84001adfac0a4dc89b0301cbadb531480117).
* Cycle C_k, k≥4: no long profiles; count two if k even (two perfect matchings), k if odd (one matching per possible unmatched vertex).

For products of disconnected components multiply the counts.

If the physical site set is itself labeled, and a fixed incidence assignment x has N minimum sites, its number of labeled allocations is exactly
\[
N!/\left(\prod_{e\in E}(1+x_e)!\prod_{v\in V}p_v!\right),
\quad p_v=\max(0,3-\deg v-s_v).
\]
Summing this expression over the transfer assignments gives the labeled-site incidence count; it still does not count particular completed tournaments or directed cyclic orderings.

## 4. Symmetric subdivided claw: explicit count for every arm length

With three named arms each of length k, the minimum physical carrier has exactly
\[
C(k)=
\begin{cases}
1 & k\text{ even},\\
b^3+3b,\quad b=(k+3)/2 & k\text{ odd}.
\end{cases}
\]
For odd k≥3 set r=(k−1)/2: each uncontacted leg has b=r+2 choices, each contacted leg one, and the cubic center permits zero or two contacted legs. At k=1 the even/odd leg weights are likewise b=2 and 1, so the same formula covers it (14 profiles). Up to permutation of the three arms the count is binom(b+2,3)+b for odd k, 1 for even k. At k=1, direct sorted triples of extras in {0,1,2} with even sum give six orbits, agreeing with that expression; at larger odd k this is the unordered triple of uncontacted types or an uncontacted type with two identical contacted legs.

First named counts 14,1,36,1,76,1,140; arm-unlabeled counts 6,1,13,1,24,1,40. These counts are distinct from the alternating minimum *site sizes* 9,12,18,21,27,30,...

Independent brute enumeration of x∈{0,1,2}^E for k=1,...,5 verifies named counts 14,1,36,1,76 and unnamed arm orbits 6,1,13,1,24 by the exact local parity and equality test of §1. At k=5 there are 3^15 assignments; this is a finite check of the symbolic formula.

The [literal conflict table](https://github.com/eliottcassidy2000/math/commit/44c6e64cc7229ec5942862ac768bd5957e70c43a) keeps named intersections; [complement support](https://github.com/eliottcassidy2000/math/commit/87533b9f8edbe2255f31a001ef9856b1eb6af4b0) keeps occupied sites; [simplicial incidence](https://github.com/eliottcassidy2000/math/commit/011ddbff5f470213469a5727a759eb7c7680b391) keeps the literal cells. Compression to the cubic skeleton retains the missing parity rather than assigning an approximate independent chain density. This is a count of minimum marked incidence carriers, not an unrestricted zero-free or tournament Hamilton theorem.
