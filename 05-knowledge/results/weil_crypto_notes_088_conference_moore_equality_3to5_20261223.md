# Exact Moore equality in the conference trade forces degree 3, 7 or 57

Ordered session 088, [pinned heading only](https://github.com/anthropics/crypto-notes/blob/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000088-unconditional-key-agreement-concrete/README.md). Independent graph theory.

In the all-degree-two low-support conference sector of sessions 086–087, write t=4r, n=4k+1, d=2r−1−k. Then **if the complement bound d²≥r−1 is attained with k≥7, d∈{3,7,57}.** A genuine Moore graph of that degree is recovered, with additional signed orientation constraints. Existence of any equality trade is not established.

## Exact compression

From session 087, Q Qᵀ=QᵀQ=(4k−3)I, Q_ii=1, and unordered off-diagonal paired magnitudes are (0,0),(2,2),(0,4). Set Q=I+2(X+Y) where X=(Q+Qᵀ−2I)/4 and Y=(Q−Qᵀ)/4 are integral symmetric/skew matrices with zero diagonal. Normality gives XY=YX; the norm equation is

X+X²−Y²=(k−1)I.

Define R as the simple graph with edge ij exactly when both Q entries have magnitude 2. Over F₂, X+Y is its adjacency matrix. Commutation gives

X ≡ (k−1)I+R² mod 2.

Let s_i be R-degree at vertex i. If ij is not an R edge, X_ij is odd exactly when the Q pair has magnitudes (0,4), otherwise it is zero. Consequently the number o_i of nonneighbors with an odd number of R common neighbors equals the number of (0,4) pairs at i. Equality of row and column norms implies that the counts of magnitude-four entries in the row and column are both (k−1−s_i)/4. Therefore

o_i=(k−1−s_i)/2 ≤ s_i(d−1),

since s_j≤d for all j and there are at most s_i(d−1) two-step non-return walks from i. In particular s_i(2d−1)≥k−1.

If d²=r−1 then k−1=2d²−d, so every s_i=d. The inequality is saturated at every vertex: every two-step non-return walk ends at a nonneighbor, and every such nonneighbor is reached exactly once. R is a degree-d Moore graph: no triangles or four-cycles, diameter two, order d²+1.

Its adjacency satisfies R²+R=(d−1)I+J. Its two nonprincipal eigenvalues are (−1±sqrt(4d−3))/2. If that square root is irrational their multiplicities match and trace zero forces d=2. Otherwise write q=sqrt(4d−3); multiplicity integrality gives q|d(d−2). Multiplying by 16 and reducing modulo q gives q|15. Hence d=1,3,7,57; d=1 has k=2 and is excluded by our scope.

## A signed obstruction kills the entire degree-two Moore branch

At equality, R is triangle-free. Since X≡(k−1)I+R² mod2, R edges have X_ij=0 and Q entries are opposite signs of magnitude2. Every nonedge has exactly one magnitude-four entry, so orient the complement accordingly and call its adjacency O.

For any R edge ij, the row dot product of Q at i,j has canceling diagonal contributions, no magnitude-two/magnitude-two term (triangle-free), and all magnitude-four/magnitude-four products divisible by 16. Reducing modulo 16 thus forces an even number of mixed magnitude-two/magnitude-four intersections. These correspond to oriented complement edges from i to a different R neighbor of j, or from j to another R neighbor of i.

Now count over every undirected R edge. Each oriented complement edge xy has a unique common R neighbor z; it contributes exactly once, to the mixed count at xz if oriented x→y, or yz if oriented y→x. Hence the total of the even mixed counts must equal the number of complement edges, r d(d−1)/2. At d=2, r=5, this count is 5, impossible. Thus the five-cycle cannot realize equality. The next possible Moore branch is d=3 (Petersen), followed by 7 and hypothetical 57.

Independent exact check at d=2: the complement is itself a five-cycle, regular orientation requires one directed cycle, and the 2^10 sign choices for the two orientations all fail QQᵀ=25I. The parity argument is stronger than the census.

## The remaining frontier

d=3 implies (r,k,n,t)=(10,16,65,40). However t=40<3(n+1)/4, so the low-support assumption is consistent. The question is whether the Petersen graph can support a balanced orientation of its complement with signed Q satisfying QQᵀ=61I; this is an explicit finite problem. The equality condition does not assert a Moore-57 construction.

## Connections

This realizes the previously abstract degree-two/degree-three Moore transition: the pentagon is excluded by the signed mod-16 gluing, while the Petersen branch survives this particular obstruction. The old tetrahedral pair-contrast register gives Q; the 1/8 wedge odd/even table logic motivates the mod-16 read; and the historical degree-two odd-cycle classification provides R. It builds on Neményi's conference support bound and Hardy's deck cut estimate, rather than assuming that the original Erdős 151 problem is equivalent to this extremal trade.
