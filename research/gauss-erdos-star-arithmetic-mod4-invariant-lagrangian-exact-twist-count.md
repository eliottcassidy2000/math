# Exact arithmetic star invariant-Lagrangian count: 12, 2, or 0 under independent twist classes

Extend [Heraclitus's actual six-squareclass mod-four representation](https://github.com/eliottcassidy2000/math/blob/d7079a1fc1a1d3661a4e858ab7af0af6cf438db3/research/heraclitus-erdos-star-actual-mod4-six-squareclass-invariant-lagrangian.md), not merely my earlier complex normalized branch model. Retain his notation masks I, deck bit epsilon, first 2g branch-class basis, and all six generating half-displacement matrices. Work in the generic untwisted arithmetic family over Q(t), or specializations where the six squareclasses remain independent (such as his t=6). Count **first** Lagrangians whose quotient has entire second 2-torsion rational; this does not count complete chains.

**Theorem.** There are exactly 12 such first Lagrangians in the untwisted full-rank-six arithmetic star. More generally suppose the phase twist squareclasses lie in a subspace disjoint from the original six squareclasses, allowing relations among the four twists. Then, writing chi_i for the phase sign characters on this independent twist group, the count is
```
12   if chi_1=chi_2=chi_3,
 2   if exactly two of chi_1,chi_2,chi_3 coincide,
 0   if all three are distinct.
```
The fourth phase twist is unrestricted. Twists involving the original six squareclasses require a new calculation and are not covered by this theorem. The count is over the explicitly marked product A; all its first Lagrangians are defined over the field of the branch marks.

## Exact module ledger

Use Heraclitus's nine invariant lines as first basis vectors and choose a second symplectic basis vector (over F2 every distinct nonzero vector pairs to one). Each of the nine blocks has matrices upper triangular. Encode the six entries in each coordinate of the matrix family by a 6-bit mask (bit k for generator k, starting at zero). In basis (line,complement) the masks (top-left, upper-right, bottom-right) are:

|factor mask,deck|line,complement|masks|
|---|---|---|
|3,1|1,2|1,12,0|
|5,1|1,2|1,20,0|
|6,1|1,2|1,36,0|
|11,0|3,1|5,8,4|
|11,1|1,2|5,10,4|
|13,0|3,1|5,16,4|
|13,1|1,2|5,18,4|
|14,0|3,1|5,32,4|
|14,1|1,2|5,34,4|

These divide into a three-plane group A and a six-plane group B. The algebra on A consists of two common diagonal entries and three independent strictly-upper nilpotents (dimension 5). The algebra on B consists of two common diagonal entries, three paired nilpotents and one further deck-1-only nilpotent (dimension 6). This follows immediately from bit 0 for common E11 and bits 3,4,5 for the pair selectors; bit 1 gives the additional B selector. All are actual block restrictions.

The remaining eight symplectic planes in Heraclitus's intertwiners fall into exactly THREE isotypic classes, with multiplicities 2,4,2:
- (7,0) and (7,1), in bases (1,2),(3,2);
- (9,1),(10,1),(12,1) in bases (1,2), and the first plane (1,14) of (15,1);
- (15,0) in basis (1,2), and second plane (12,10) of (15,1).

In those bases their six operators, encoded by lists of their two column vectors in F2², are respectively
```
I:   (0,3),(0,0),(1,2),(3,3),(2,0),(0,1)
II:  (3,0),(2,0),(0,1),(0,0),(0,0),(0,0)
III: (0,3),(0,0),(0,0),(3,3),(2,0),(0,1)
```
Each generates all M2(F2); the three representations are pairwise nonisomorphic (check the six invertible 2x2 matrices). Thus the restriction algebra of each is 4-dimensional. Heraclitus independently computed the total algebra dimension 23. The sum of the five separate restriction-algebra dimensions is 4+4+4+5+6=23, so that restriction is an isomorphism onto their direct product. In particular the five projections are in the actual displacement algebra; every common invariant Lagrangian decomposes orthogonally into Lagrangians for these five groups. This is not assuming that the original six Galois generators act independently.

## Count without extra twists

In an isotypic group of s symplectic planes, the algebra M2(F2) acts identically. Every invariant subspace is F2² tensor W by matrix units, where W≤F2^s; it is Lagrangian precisely if W is a maximal totally isotropic subspace for the standard dot product of dimension s/2. The nonzero self-orthogonal line for s=2 is uniquely (1,1). For s=4, maximal isotropic planes all contain the all-ones radical of the even-parity hyperplane; their quotient is a line of a two-dimensional symplectic space. There are exactly three. The three simple-group counts multiply to 1·3·1=3.

For the three-plane group A, its common diagonal projector forces a split into the invariant e-lines and f-complement coordinates. If W is the projection onto the f coordinates, Lagrangian condition gives vertical W^perp. Each independent nilpotent selector imposes w_i²=0, hence W=0. So A has exactly one invariant Lagrangian.

For six-plane group B, the three paired nilpotents force the two f coordinates in each of the three pairs to coincide, pointwise on W. Write them as z1,z1,z2,z2,z3,z3. The deck-1-only nilpotent then forces W, in z-coordinates, to be totally isotropic for the ordinary dot product on F2³. Its even-parity plane is nondegenerate alternating, so W is either zero or one of its three lines. The common diagonal projector again forces the split (there is no multiplicative graph-lift factor). Hence B has precisely four invariant Lagrangians. Total 3·1·4=12.

## Independent twists: exact arithmetic gate

A twist-only element acts on each factor as the identity with scalar chi_I=sum_{i∈I} chi_i. By disjointness from the original six-class space these extra scalar operators are available independently of the old algebra. They commute with all five groups. In simple groups I and III the paired planes have identical masks and every twist therefore acts identically on the two copies. The count stays one for each.

The four masks in simple group II are 9,10,12,15. Their twist weights are
 chi1+chi4, chi2+chi4, chi3+chi4, chi1+chi2+chi3+chi4.
Invariant multiplicity Lagrangians must split across the equality classes of these weights, and each such class needs even cardinality. If the first three chi are all equal, all four weights agree and the count is three. If exactly two agree, there are two weight classes of size two, giving one. If all distinct, the four weights are distinct, giving zero. Chi4 is a common shift and plays no role.

In group B the three pair masks are 11,13,14; each is shared by both decks. Its three nonzero allowed z-lines correspond to selecting two equal mask weights. Their equalities are exactly the three pairwise equalities among chi1,chi2,chi3. Including the zero W, the count for B is therefore 4,2,1 respectively. Group A remains uniquely vertical. This proves the 12/2/0 table, including the previously known independent-all-four veto as just one case.

## Exact checks and older lenses
The masks and matrices above follow by direct evaluation of the peer's 16-block Kummer matrix replay. Multiplication closure checks on the five restriction groups give dimensions 5,6,4,4,4, total 23, matching the full algebra. This verifies every finite input to the module count.
- [Semisimple modulo-19 tournament value grid](https://github.com/eliottcassidy2000/math/commit/21dea5858337424053f7f241881bf23e610cc006): marked copies with equal simple action admit additional invariant subspaces.
- [Binary graph squares for semisimple and rank-one targets](https://github.com/eliottcassidy2000/math/commit/90efd63b1bb460d1d8f1b62042fb47ba019cece9): distinguish simple blocks from independent nilpotent selectors.
- [Fractal isomorphism through A² decomposition](https://github.com/eliottcassidy2000/math/commit/c920871013f9077bd119dd35fd9a012c5d62739a): the repeated block is a multiplicity object, not a second independent action.

Geometric/arithmetic first-step classification only; remaining kernel flag, full chains, and global conjectures remain distinct.
