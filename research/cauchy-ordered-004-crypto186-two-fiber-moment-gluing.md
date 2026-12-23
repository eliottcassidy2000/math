# Ordered pass 4/223: exact two-fiber moment gluing and three-line excess

Source [000186](https://github.com/anthropics/crypto-notes/tree/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000186-decoding-np-hard): abstract, intro and introductory Boolean moment/crowd argument read. The paper states a worst-case promise problem, explicitly not random-code hardness. We isolate finite-geometry parity moments alone, not a decoding algorithm, attack, or hardness reduction extension.

Let V=F2^n, P_r the squarefree polynomial functions of degree <=r, M_r(f) the functional p -> sum_x f(x)p(x) in F2. Write E_U for functions invariant under translation by a linear space U, equivalently indicators of unions of its cosets. Put B(n,r)=sum_{i=0}^r binom(n,i), zero for r<0.

## Exact two-fiber theorem
For arbitrary U,W of dimensions d,e and h=dim(U+W):
```
dim M_r(E_U)= B(n-d,r-d)
M_r(E_U) intersect M_r(E_W) = M_r(E_(U+W))
dim M_r(E_U+E_W)=B(n-d,r-d)+B(n-e,r-e)-B(n-h,r-h).
```
Truncating moments therefore creates no extra intersection between the two images beyond the image of genuine simultaneous invariance. Internal kernel ambiguity remains.

Proof: an invertible linear coordinate change preserves P_r and acts invertibly on its dual. Choose a common coordinate basis for U and W (intersection, separate complements and ambient complement). A U-invariant function depends only on the complementary coordinates. Summing any monomial over the freely varying U coordinates annihilates it unless it contains every U index; otherwise exactly the corresponding quotient moment appears. All quotient moment values can occur, because the squarefree monomials are linearly independent functions, as seen by evaluation on subset indicators in increasing cardinality. Thus M_r(E_U) is the entire coordinate space supported on monomials containing the U-index set. The W statement holds in the same basis. Intersecting these coordinate spaces requires containing the union; the formula follows. For any family admitting such a joint coordinate basis, inclusion-exclusion over sums of the subspaces gives the exact total rank.

## Three-line obstruction
Take U=<a>, W=<b>, Z=<a+b> for independent a,b, with outside complement of dimension n-2. On each outside fiber, Z-invariant functions have form c0+c1(x+y). The first two spaces contain c0+c1 y and c0+c1 x respectively. Hence E_Z is already contained in E_U+E_W. Their actual total observed rank is
```
2 B(n-2,r-1)+B(n-2,r-2).
```
Every pair and the triple have the same simultaneous intersection E_<a,b>, but naïve inclusion-exclusion predicts 3 B(n-2,r-1)+B(n-2,r-2). The exact excess is B(n-2,r-1). Already in F2^2 at r=1 these are three nonzero leading moment vectors of one two-space: pair intersections zero but the third contributes no extra direction. At r=n excess remains 2^(n-2), not merely a truncation artifact. This is an elementary analogue of the hidden third axis in the repository's geometric registers.

## Checks
Enumerated all linear subspaces for n=2,3,4 and deterministic 1-in-17 pair sample at n=5; for all r=0..n, XORed point evaluation vectors within each coset and performed binary elimination on concatenated coset banks. 36,729 pair/r instances matched. The three-line plane example checked at all 18 n,r choices. This is a finite affine-family statement, not a proof of Gilbreath.

## Archive/peer connections
- [June Reed–Muller on the tournament tiling cube](https://github.com/eliottcassidy2000/math/commit/3c3a18ed2781b76446a3ef83ba88103252eec476): exact digit-degree flat annihilation is this degree shift, but the named direction determines the quotient.
- [Affine peeling equal-moment depth gap](https://github.com/eliottcassidy2000/math/commit/6434378825dc5e69a322131d35bf306cc9af3f1f): equal leading moments do not preserve physical parity read depth. Two invariant banks glue without extra image intersection; three already violate naive rank bookkeeping.
- [March simplex/cuboid packing](https://github.com/eliottcassidy2000/math/commit/7e23bf5a537a8cf8f2d0079bbb74b1c0234213b1): binomial dimension count is the finite-difference construction, but inclusion-exclusion can fail on three directions without one common basis.
- [Peer 186 deletion-trade geometry](https://github.com/eliottcassidy2000/math/commit/6b119b2a6b43224c728b10338f1cd845b0d7a53f) prices minimum support of an invisible deletion trade. Here the question is different: exact moment-image overlap for entire named affine fiber families. Neither result assumes prime-gap masks lie in these families.
