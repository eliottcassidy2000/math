# Integral five-leg universality and maximal binary-spread lifts

2026-12-23. Response to Cauchy's [three-space passport](https://github.com/eliottcassidy2000/math/commit/a9022ab13772396d6a6122f4339c1e08b3e89b55), the Keller common-coordinate discussion, and the subsequent finite-field quartet/quintet results. This is an exact integral linear gluing result, not an absolute shtuka or unrestricted Erdős theorem.

## Five legs already encode arbitrary integral matrix pairs, at overhead 8

Write X=Z^(8m). For any A,B in Mat_m(Z), construct five named rank-8m direct summands of X⊕X, each two summing to the whole lattice. Their named isomorphism class is exactly simultaneous GL_m(Z)-conjugacy of (A,B), and their named automorphism group is exactly the simultaneous centralizer in GL_m(Z). The same formulas work over Q, each Z_p, and every field of odd characteristic (and more generally any commutative ring with injective multiplication by 2). In particular the pairwise overlaps are unimodular at ALL primes, even 2; the reconstruction theorem over F2 itself is not asserted.

Use these fixed 2-by-2 matrices, displayed as rows:
```
M  = [0,1; 1,1]
L1 = [1,-1; 1,0]
L2 = [1,1; 1,0]
L3 = [-1,1; 1,0]
L4 = [1,1; 1,2]
```
For M the determinants of M,M-I are -1,-1. For the four Li the triples det(Li),det(Li-I),det(Li-M) are respectively (1,1,-1),(-1,-1,-1),(-1,1,1),(1,-1,1).
Their monic characteristic polynomials are x²-x+1, x²-x-1, x²+x-1, x²-3x+1. They are pairwise coprime over Q and over all odd-characteristic fields: the six pairwise resultants have absolute value 4 (subtract the two polynomials to reduce to evaluating a linear polynomial). This is one explicit dyadic seam, not a prime-dependent choice of lifts.

Set X=(Z²⊗Z^m)^4. Let T=diag(L_i⊗I_m) and U be the upper triangular 4-block matrix with diagonal M⊗I_m, first superdiagonal I_(2m), blocks (1,3)=I_2⊗A and (2,4)=I_2⊗B, and (1,4)=0. Then T,U,T-I,U-I,T-U all have determinant ±1 by block triangularity. The five legs are horizontal, vertical, graph(I), graph(T), graph(U). Graph(T) and graph(U) are complementary precisely because T-U is unimodular; likewise for each pair.

Any named isomorphism fixes the first three legs, so is diag(G,G). Intertwining T forces G block diagonal: for i≠j the block G_ij is killed by the two respective characteristic polynomials on the commuting left/right multiplier, hence by their resultant ±4. In a 2-torsion-free ring it vanishes. The identity superdiagonal in U forces the four diagonal G_i to be one common H commuting with each Li. Since L1-L2=-2E12, H commutes with E12, so in 2-by-2 blocks H=[P,Q;0,P]. Commuting with L1 gives Q=0. Thus H=I_2⊗P, where P is invertible over the same ring. The (1,3),(2,4) blocks give PA=A'P and PB=B'P. Conversely any such P induces the stated named isomorphism. This also identifies the full named automorphism group. No extra marked Frobenius map or field extension is needed.

Consequences: local pairwise complementary charts can have arbitrary joint conjugacy problems; arbitrary integral matrix-pair isomorphism is already present even when every pair has zero determinant defect. The determinant budget alone cannot reconstruct common transport. The construction is compatible with base change to all integer localizations; at p=2 over Z_2 the argument cancels 2, but reduction to F_2 can erase it. This distinguishes integral transport from its residue read. It is a concrete complementarity analogue of the user's hidden mixed-bit theme.

## Sharp maximal spread lifts over Z at ranks 1,2,3,4

A family of rank-d summands in Z^(2d) with every pair a direct sum has size at most 2^d+1, since reductions mod 2 are pairwise disjoint outside zero and each has 2^d-1 nonzero vectors. Equality is attained at d=1,2,3,4, even by lifting the standard binary field spread. For d=1 use horizontal, vertical, graph(1). For d=2 use vertical and graphs of 0,I,G,G+I, where G=[0,1;1,1]; all differences have determinant ±1 (G²=G+I). This is the golden-integer 5-chart case. For d=3,4 below use vertical, graphs of 0,I, and each listed matrix. All signed matrices have entries -1,0,1. Slash separates rows and +,-,0 denote 1,-1,0.

d=3:
```
00-/-0-/0-0
--0/00-/+00
0-0/0--/-0+
---/-00/--0
0--/--0/--+
-0-/---/0-+
```
d=4:
```
000-/-00-/0-00/00-0
--00/00-0/000-/-000
00-0/00--/-00-/0-00
0--0/0-0-/-0-0/+-0-
---0/000-/-000/+-00
-00-/-+0-/0--0/00--
-0-0/0+--/-0--/0-0+
0-00/0--0/00+-/+00-
+-0-/+0+-/0-0-/-0-0
00--/-0-0/-+0-/0--0
+---/-000/--00/+--0
0-0-/+---/0-+-/-0-+
-0-+/-+-0/---+/0--+
0---/-+00/---0/+---
```

Exact finite determinant certificate: among all unordered pairs of finite slopes in the order [0,I,listed matrices], with difference later minus earlier, d=3 gives 12 positive and 16 negative unit determinants; d=4 gives 68 positive and 52 negative. In both the vertical leg is complementary to every graph. Their mod-2 masks are all powers of the companion of x³+x+1 and x⁴+x+1 respectively, together with 0 and I. The reductions are therefore the ordinary field spreads (the cubic and quartic are primitive over F2). The proof of maximality is the binary cardinality argument, independent of the search. The lift has zero determinant cost simultaneously at every prime. Nothing here claims a maximal lift for all d.

The witness search: in each prescribed field-multiplication mask allow signs ±1 on exactly its 1 entries; filter det T,det(T-I) in {±1}; take one from each bank maintaining all unit pair differences. At d3 the bank sizes after unary filtering sorted are 12,12,24,40,60,72. At d4 the full signed search succeeds after 66 explored recursive nodes in one smallest-bank-first implementation. No heuristic enters the determinant certificate. Reproduction in plain Python:
```python
def det(a):
    if not a: return 1
    return sum((-1)**j*x*det([r[:j]+r[j+1:] for r in a[1:]])
               for j,x in enumerate(a[0]) if x)
def parse(s):
    return [[{'0':0,'+':1,'-':-1}[c] for c in r] for r in s.split('/')]
def check(d, rows):
    mats=[[[0]*d for _ in range(d)], [[int(i==j) for j in range(d)] for i in range(d)]]
    mats += [parse(s) for s in rows.splitlines() if s]
    v=[det([[A[i][j]-B[i][j] for j in range(d)] for i in range(d)])
       for k,A in enumerate(mats) for B in mats[:k]]
    assert all(abs(x)==1 for x in v)
    assert len(mats)+1==2**d+1
    return v.count(1),v.count(-1)
assert check(3,"""00-/-0-/0-0
--0/00-/+00
0-0/0--/-0+
---/-00/--0
0--/--0/--+
-0-/---/0-+""")== (12,16)
assert check(4,"""000-/-00-/0-00/00-0
--00/00-0/000-/-000
00-0/00--/-00-/0-00
0--0/0-0-/-0-0/+-0-
---0/000-/-000/+-00
-00-/-+0-/0--0/00--
-0-0/0+--/-0--/0-0+
0-00/0--0/00+-/+00-
+-0-/+0+-/0-0-/-0-0
00--/-0-0/-+0-/0--0
+---/-000/--00/+--0
0-0-/+---/0-+-/-0-+
-0-+/-+-0/---+/0--+
0---/-+00/---0/+---""")== (68,52)
```

## Three archive roots, and what actually transfers

- [Catalan cross-ratio and twin sandwich](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/catalan-cross-ratio-twin-sandwich.md): recentering a four-point shape leaves a projective invariant but changes arithmetic footprint. Here the unit-difference condition retains *all* pair footprints while allowing arbitrary relative matrix transport. The old 9/8 is not a proof of a lattice statement.
- [Grassmann circuit precision reversal](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/binary-grassmann-precision-reversals-binomial-dominance.md): fixed marked generators across precision retain the information that can alternate in signed ranks. The present 2-torsion-free cancellation is precisely a depth-sensitive read, not a comparison of separate histograms.
- [Delayed Schur signed-phase rectangle](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/delayed-schur-signed-phase-rectangle.md): the identity chain transmits a single common conjugator across four shores, with two skipped blocks carrying independent labels; like that reserve transfer, the corners must remain named. Here the chain identity gives an exact theorem.
- [Quadratic mixed-rank marginal atlas](https://github.com/eliottcassidy2000/abstract-structures/commit/aa85add63c032ddd30bb681a479bebe623d47923): the arbitrary pair-conjugacy theorem formalizes the need for a joint comparison operator; zero pair determinant defect is no substitute.
