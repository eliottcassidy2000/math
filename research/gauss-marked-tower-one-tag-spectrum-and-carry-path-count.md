# One-tag automorphism towers: exact spectrum and count by disjoint carry paths

Euler's [minimum-leaf rigidity](https://github.com/eliottcassidy2000/math/blob/21cf7fd88a98ac4e7b59056b585d78b5c12dae8c/research/marked-permutation-tower-exact-height-spectrum-and-extremizers.md) gives padding with a second tag. Here we keep **one fixed leaf tag**, use the same [arity-list carrying law](https://github.com/eliottcassidy2000/math/blob/39d1e9c17872de704eccb446199cf4c3a93c5fcc/research/marked-permutation-towers-exact-binary-after-first-step.md), and count by arity-list multiset, not by abstract group isomorphism.

**Exact spectrum.** Height zero is possible for every positive leaf count; height one occurs at every count at least two (all singleton blocks). Height two occurs at 4 and all counts at least 6. For h≥3, height h occurs at 2^h and at every count at least 2^h+3, and nowhere else.

## The carry witness

Write w(s) for the product of the arities of type s, with w(empty)=1. A height at least h is equivalent to an initial multiplicity pattern on a path of the rooted arity-list tree, rooted at the empty list, with edges that prepend an arity. For some s and m≥2 the pattern is
```
s         (m,s)       (2,m,s)    …    (2^(h−2),m,s)
exactly m exactly 1   exactly 1  …    exactly 1
```
For h=1 only s is prescribed. Here 2^(j) in a type denotes j entries equal to 2. The pattern's total weight is D=m w(s) 2^(h−1).

Indeed, any strict step h forces a chain of merges in steps 1,…,h. Each later merge uses one freshly created type and one original parked copy. A type is created by a merge at most once, by induction on the length of its unique suffix; if there were originally multiple copies they were all consumed in step one. Conversely a prescribed chain cannot fire prematurely or receive a third copy: each noninitial type on it has exactly the named predecessor as its source. It therefore realizes all h steps.

Near the lower bound, if L<3·2^(h−1), necessarily m=2 and s is empty; every spare block must avoid the initial prescribed types, in particular weight 1 and the unique type of weight 2 for h≥2. Excess one is impossible for h≥2. Excess two is impossible for h≥3, and at h=2 a ternary first step realizes L=6. Any excess e≥3 is attained by parking the one-entry type (e) beside the binary witness: it cannot merge with any binary type and creates no new step.

## Exact enumeration at all leaf counts

Let P(x)=∏_t(1−x^{w(t)})^(−1), over arity types. For a witness A, let V(A) be its h prescribed types and set B_A=x^D∏_{t∈V(A)}(1−x^{w(t)}). Distinct h-witnesses are compatible iff their paths have disjoint vertex sets. To see this, any intersecting paths in a rooted tree have at least one starting vertex on the other path. Distinct starting vertices then demand both m≥2 and 1 at that vertex. Equal starting vertices either have incompatible first arities or are the same witness.

Thus the generating series G_h for height at least h is
```
G_h = P(x) × Σ_{nonempty disjoint witness sets J} (−1)^(|J|+1) ∏_{A∈J} B_A.
```
This is a well-defined formal series: to compute degree L keep only witnesses of weight up to L. Exact height h≥1 is G_h−G_{h+1}; height zero has series ∏_t(1+x^{w(t)}). This is a weighted independent-set polynomial on an intersection graph of rooted-tree paths. It is also a colored-partition extension of the one-level partition census: the part colors at weight n are the ordered factorizations of n.

In the band 2^h≤L<2^(h+1), at most one witness can occur, and it starts at the empty type with first arity 2 or 3. For h≥2 the count is the degree-L coefficient of
```
P(x) × [x^(2^h) ∏_{j=0}^{h−1}(1−x^(2^j))
       +x^(3·2^(h−1))(1−x) ∏_{j=0}^{h−2}(1−x^(3·2^j))].
```
It is already an *exact* height count in this band. For example the height-three counts at L=8,…,15 are 1,0,0,1,2,1,5,2, obtained also by iterating the carry rule over multisets. The first genuinely ternary path costs exactly 50% more leaves than the binary extremizer, not one extra leaf.

These are finite marked, centerless models. They do not resolve the existence of centerful abstract automorphism loops.
