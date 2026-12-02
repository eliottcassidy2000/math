# The circular edit distances for three consecutive septuple heights

**PROVED with finite-exact cases.** For each $k\in\{13,14,15\}$, the minimum number of arc reversals from any locally transitive (circular) tournament, of any order, to a tournament of height $7(2^k+1)$ is **three**. Height counts directed Hamiltonian paths. In particular two reversals do not suffice for the full septuple family. The [four-edit construction](FOUR.md) gives a uniform bound at other exponents.

All three minima are achieved by **strictly decreasing** sequences on actual positive $-17$ shadows modulo 65,537. Label the consecutive circuit returns from zero. The unedited board compares clock residues $-17+u(61090)^j$ by the forward half-circle rule. The positive integer trajectories for these observations follow from the return congruence. [Positive shadow constructor](../fermat_signed_collatz_triangle_probe_20261202/RETURNS.md)

| $k$ | Sites | Displacement $u$ | Temporal pairs reversed, in order | Four successive heights |
|---:|---:|---:|---|---|
| 13 | 13 | 153 | $(6,9),(12,1),(12,0)$ | 92,355 → 89,591 → 60,077 → **57,351** |
| 14 | 12 | 58 | $(6,1),(2,4),(2,7)$ | 149,453 → 134,155 → 123,517 → **114,695** |
| 15 | 12 | 147 | $(8,0),(11,1),(11,10)$ | 305,653 → 284,699 → 280,691 → **229,383** |

## Why there is a last order to check

Let a circular tournament $T$ have two disjoint edited pairs $\{a,b\}$ and $\{c,d\}$, with resulting tournament $B$. Removing one endpoint of each edit yields one of four **cross-deletions** $D$, identical whether taken in $T$ or $B$. Any tournament path extends across one new vertex by inserting it just before the first site it beats, or appending it if it beats none. Deletion recovers the original path, so $H(D)\le H(B)$. Every nontransitive induced circular tournament of order $s$ is strong and has height at least $1+2^{s-2}$. A nontransitive cross-deletion therefore forces
$$1+2^{|T|-4}\le7(2^k+1)<1+2^{k+3},\qquad |T|\le k+6$$
for the three exponents here. [Sharp circular lower bound](../shadow_entropy_prescribed_switch_20261202/CIRCULAR-HEIGHTS.md)

The case in which **all four cross-deletions are transitive** has no order restriction and admits a separate exclusion. Remove all four endpoints to get a transitive body, in its unique transitive order. Every individual endpoint lies at one specified gap of that order, because the body together with it is transitive. Any two endpoints from different edited pairs also form a transitive tournament with the body. Their mutual arc must respect their gaps if those gaps differ.

Inside each tied gap, retain the directions of the arcs between different edited pairs. These directions are a subgraph of $K_{2,2}$, so the only possible directed cycle is a four-cycle in a gap containing all four endpoints. In that case $B$ is the ordered join of a transitive prefix, a four-site tournament and a transitive suffix. The two transitive parts have forced placement and $H(B)\le5$. In every other case choose a topological order in each gap. All arcs of $B$ agree with the resulting transitive order except possibly the two within the edited pairs. But any tournament within two reversals of a transitive order whose height is divisible by seven has height $1\bmod4$, whereas all three targets are $3\bmod4$. This proves the exclusion, including arbitrary transitive padding. [Two-chord congruence](CHORDS.md)

## Complete finite search

Use the odd edge-mark word of a signed projective order. Its rotations and reflections preserve height, allowing converse. Deleting a site merges its two neighboring edge marks by XOR. To insert a site, select its gap and either lift; this splits the previous edge mark in the two ways compatible with that XOR. For each of the three targets $N$, the program constructs all circular deletion shapes of height at most $N$ from order one upwards. Every deletion predecessor must be low. It checks the actual height of each survivor and retains all dihedral images. This builds the low shapes afresh.

For each low cross-deletion $D$, insert one site with incident outmask $q$ and choose an original site $j$. The one-edit insertion has outmask $q\mathbin{\mathrm{xor}}2^j$. The exact quadratic apex formula evaluates its height. If it is at most $N$, record both the circular extension's word and the marked edited pair. Register every rotation and reflection **of both the word and its marked pair**, including every image under the unmarked stabilizer. This lists precisely the small one-edit deletions because deleting one endpoint again recovers a low circular board. [Apex evaluation](../shadow_entropy_prescribed_switch_20261202/ONE-EDIT.md)

Now take one representative of every odd word under the dihedral action at the parent order. Visit every unordered choice of disjoint editable pairs on its literal sites. Require all four cross-deletions low, at least one nontransitive, and each one-site deletion at an edited endpoint to have a low marked one-edit survivor. These are necessary conditions. Count Hamiltonian paths of each final candidate, retaining the exact count through $N$ and capping larger counts at $N+1$.

For this last count, join vertices that compare identically with every third vertex. Components of these consecutive twin pairs are transitive modules. A vertex cannot have two outgoing twin arcs, or two incoming twin arcs, by comparing the two other endpoints. A directed chain of twin arcs is transitive, by propagating each outside comparison along the chain, which also rules out a twin cycle. Outside sites see each connected chain uniformly. In a path through modules of sizes $a_i$, the last uninterrupted run in module $i$ uses some $l\ge1$ of its vertices, in their forced order. There are $\binom{a_i}{l}$ choices and the preceding run ends in an incoming module, or the run uses the whole board. This mixed-radix subset recurrence is valid even when the final board is not circular. All operations are nonnegative, so capping preserves the equality test.

| $k$ | Parent order | Nontransitive low deletion shapes up to dihedral symmetry | Pairs of disjoint edits passing all four cross-deletions | Full candidate heights evaluated | Target hits |
|---:|---:|---:|---:|---:|---:|
|13|17|7|64,559|9,997|0|
|13|18|7|82,777|2,343|0|
|13|19|3|39,078|12|0|
|14|17|7|64,559|24,235|0|
|14|18|7|82,777|11,487|0|
|14|19|8|116,591|2,643|0|
|14|20|3|48,309|12|0|
|15|17|7|64,559|35,501|0|
|15|18|7|82,777|28,320|0|
|15|19|8|116,591|14,135|0|
|15|20|8|145,466|2,978|0|
|15|21|3|59,109|12|0|

The [direct contact-table search](double_spectrum.cpp) excludes these same three targets among two disjoint edits through order 16. Reversals sharing a site have respective all-order minima $3,7,3$ by the rooted apex inverse, also covering zero and one edit. The nontransitive bound and the all-transitive argument exhaust the remaining orders. At $k=16$ the known disjoint two-edit control on 13 sites attains $458759$, so the exclusion ends before that exponent. [Neighboring two-edit example](../shadow_entropy_prescribed_switch_20261202/DISTANCE.md)

## Reproduction

From this packet, compile with a C++17 compiler. The controls compare the ordered-module recurrence with ordinary labeled subset DP on **every labeled tournament through six sites** (orders two through six), and compare the marked extension register on **every projective odd word of orders four through nine and every possible edited pair** against its literal path count. They also read the clocks directly for all three strictly decreasing optimal witnesses and the thirteen-site positive control.

```sh
c++ -O3 -std=c++17 boundary_check.cpp -o /tmp/septuple-boundary
/tmp/septuple-boundary --controls
/tmp/septuple-boundary 13
/tmp/septuple-boundary 14
/tmp/septuple-boundary 15
```
