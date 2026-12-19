# Double cosets of the tagged carry limit: exact depth and intersection index

Let P, H=union_m P_m and K_(n,m) be the [tagged carry groups](https://github.com/eliottcassidy2000/math/blob/47635a9e0cc5b18be47d05c3e2bbeb17ad7d07c2/research/automorphism-tower-tagged-carry-limit-is-complete.md). In bank n let d_n(g) be n minus the common-prefix length of the marked leaf 0^n and its image under g_n. Thus d_n is the least stage containing g_n. The comparison between two presentations has a complete invariant finer than the [commensurator split](https://github.com/eliottcassidy2000/math/blob/ff22ad602c1215e2bc8c99e25b172d6cbac847f1/research/tagged-carry-limit-commensurator-and-continuum-gap.md).

**Double cosets.** For g,g' in P,
```
HgH = Hg'H
iff for some m, at each n either d_n(g)=d_n(g')>m,
    or both depths are <=m.
```
In other words, all unequal depth entries must stay under a single bound. Equality of depths at all large *coordinate indices* is sufficient but not required. All low-depth disagreements can be spread over infinitely many indices.

**Exact finite intersection index.** Write P_(m,N) for the first N banks at stage m, and read g on those banks. Then
```
[P_(m,N) : P_(m,N) ∩ g P_(m,N) g^-1]
 = 2^(sum_(n<=N) max(d_n(g)-m-1,0)).
```
In particular a one-level difference in a bank costs nothing in this index: the two marked siblings still have the same stabilizer. Each additional unresolved level contributes exactly one bit to the base-two logarithm of the index.

## Proof: comparison of two vertices in a binary tree

Fix n and m<n. On level n-m, the image of the all-zero vertex determines the right coset of its stabilizer K_(n,m). The left stabilizer acts on such images, with one orbit for the marked vertex and one for each shorter common-prefix length l<n-m. For l<n-m, the orbit consists of all descendants at this level in the sibling subtree branching off at level l+1: preserving the marked vertex allows arbitrary automorphisms in that subtree. There are 2^(n-m-l-1) such descendants. For the marked vertex the orbit size is one. The leafwise symmetric base lies in the stabilizer and does not change these orbits.

It follows that a K_(n,m) double coset retains the exact d_n if d_n>m, and otherwise records only membership in K_(n,m). These classifications assemble coordinatewise since P_m is a full product, so any coordinate witnesses can be chosen simultaneously. Taking the increasing union over m proves the H double coset claim. The finite index is the product of the orbit sizes by orbit–stabilizer, with no constraint at n<=m. This proof also gives the finite number of double cosets, prod_(n<=N)(1+max(n-m,0)).

## What it means to lose all bounded-depth differences

This double-coset equivalence has exactly the continuous reduction complexity of eventual equality of rows of binary arrays. For each depth r>=1 take the binary row marking the indices n with d_n(g)=r. Two such arrays agree in all sufficiently high rows precisely when g and g' belong to the same double coset, by the criterion above. The row encoding is continuous. Conversely, partition an infinite set of bank indices into disjoint infinite bins for rows r, with every index in bin r at least r. At the coordinate for a row bit, choose depth r for a 1 and depth zero for a 0 (both can be realized by fixed group elements of that bank); use identities elsewhere. The resulting continuous map reduces eventual equality of rows to the double-coset relation. Thus the invariant is not merely a list of finitely many bad banks nor the single statistic sup_n d_n.

Every individual double coset has Haar measure zero: at any fixed m, a given double coset of P_m has probability at most 1/2 in each bank n>m (each shell requires the image of a uniform marked vertex to take one particular branch, or to be that vertex). Independence across all n>m gives zero, and HgH is the countable union over m. Yet every finite projection of HgH is the full finite product, since H surjects there. This matches the [triangular Haar depth law](https://github.com/eliottcassidy2000/math/blob/28077ffed9bcfacd41d310f7fccc71dad8ec5427/research/tagged-carry-maximum-depth-triangular-haar-law.md): the maximum tests membership in one subgroup, while the rows retain precisely enough to compare two different marked presentations. Nothing here yields a finite-group automorphism cycle.
