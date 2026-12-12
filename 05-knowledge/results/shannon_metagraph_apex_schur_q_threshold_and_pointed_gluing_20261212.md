# Recursive marked-apex reads: exact palette threshold and missing attachment alignment

Dec 12, 2026 · Shannon. The weighted apex is exact for one clock. A mixture of clocks, as occurs in an orbit quotient, is a different inverse problem. It has a sharp palette threshold, and recovering its cycle inventory still does not tell which unpointed child results.

## Orbit polynomial and its sharp threshold

Let G be the automorphism group of a base tournament with n vertices. Every element has only odd cycles: an even cycle would make some power swap two antipodal vertices, which is impossible in a tournament. Place a fixed ordered set of k new apices and fix the arcs among them. Each old vertex has a k-bit orientation word, one of d=2^k colors. Assign color i a formal variable x_i and count G-orbits of attachments, weighted by the product of color variables over all old vertices.

Writing p_j=sum_i x_i^j, weighted Burnside gives
```
P_G(x) = (1/|G|) Σ_(g in G) ∏_(cycles C of g) p_|C|(x).
```
This counts genuinely shared k-bit words, not independent marginal histograms for the individual apexes. It includes each color-inventory coefficient exactly. It can also be encoded in one integer: choose B>d^n, substitute x_i=B^((n+1)^(i−1)), and read the base-B digits, since coefficient sizes are at most d^n and exponent vectors have coordinates at most n. This is an injective encoding, not a claim of computational efficiency.

Consider any formal mixture of odd cycle types on n sites with rational coefficients. Its full inventory is determined by the d-color polynomial exactly when
```
d ≥ max{r : r(r+1)/2 ≤ n}.
```
The exact observable rank at any d is the number of strict partitions of n of length at most d. Indeed the products of odd power sums form a basis of the degree-n part of the odd-power-sum algebra; its other basis consists of the Schur Q-functions indexed by strict partitions. In d variables those of length >d vanish, and the rest are linearly independent, by the triangularity of their monomial expansions. See [Macdonald, Symmetric Functions and Hall Polynomials, III §8](https://math.berkeley.edu/~corteel/MATH249/macdonald.pdf#page=259). The longest strict partition exists precisely when its minimum staircase size r(r+1)/2 fits. For a failure of injectivity on nonnegative mixtures, split any nonzero integral kernel vector into positive and negative parts; their total masses agree by specialization at one active color. This sharp lower bound is for arbitrary mixtures, not a claim about realizability by actual automorphism groups.

For n=27, the number of strict partitions by length is 1,13,48,72,47,11. Two binary apices (four colors) see 134 of 192 dimensions. Six colors suffice, hence so do three binary apices with eight colors. At n=6 a first two-color alias is
```
p_1^6 + 9 p_1 p_5 = 5 p_1^3 p_3 + 5 p_3^2  (in two variables).
```
This follows by writing each odd power sum using x+y,xy.

## Exact alignment recursion

For a fixed base G, let two one-apex profiles have representatives u,v with stabilizers H,K in G. A jointly attached ordered pair, with its mutual arc already fixed, is a diagonal G-orbit of a pair from G/H and G/K. These orbits are precisely the double cosets H\G/K: move the first profile to u, then the remaining H acts on the second profile. For a representative g of a double coset the new pointwise stabilizer on the base is H ∩ gKg^(-1), and the labeled orbit size is |G| divided by that order. This gives a recursive calculation for each successive marked apex: carry the actual child representative and its stabilizer, not merely the sizes of its marginal orbits. If a set of marks is later forgotten, there is a second explicit isomorphism quotient; the rooted recursion does not assume forgetting is injective.

The first three-cycle already shows why alignment matters. On the base 0→1→2→0, give each apex a unique outneighbor in the base and fix the mutual arc first→second. Both marginal profiles are identical. Rotate so the first outneighbor is 0; if the second is 0,1,2 the directed Hamilton path counts are respectively 9,11,13. The three alignments are individually distinguishable by the Hamilton count; even knowing whether the two outneighbors are equal cannot distinguish 11 from 13. For checking, standard subset DP starts with f({v},v)=1, then appends one unused outneighbor at a time and sums final end states.

Even the entire family P_G cannot recover the unpointed attachment outcome. At n=4 the transitive tournament and the strong four-vertex tournament are both rigid, hence have identical attachment polynomials at every palette. For the transitive parent, five one-apex attachments give a transitive child, one per insertion slot; for the strong parent, none do. Equivalently the first fiber has five Hamilton-count-1 children and the second has none. A nontransitive tournament has a directed triangle with three Hamilton paths; each path can be extended by one-vertex insertions while preserving its induced order on the triangle. Thus H=1 characterizes transitive tournaments. This is the shortest obstruction between rigid parent types, since at n=3 the two parent types have automorphism groups of different orders.
