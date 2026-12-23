# Petersen conference extension: exact two-shore Gram and fifteen-bit completion

Ordered session 090. [Pinned source heading only](https://github.com/anthropics/crypto-notes/blob/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000090-broken-pke-designs/README.md). Pure matrix combinatorics.

The preceding 264 Petersen norm-block classes are only local. We now give a necessary-and-sufficient remaining global extension problem; crucially it is the SAME one for every norm block, and its complement consists of two *untwisted* Petersen shores.

## Recover the ordinary symmetric conference matrix

Border a conference Seidel S of order65 with a zero and an all-ones row/column, so C²=65I of order66. In the low-support equality case there are 20 opposite pairs among 40 changed vertices (ten alternating four-cycles). Orthogonal contrast and sum coordinates on those pairs give the block decomposition into a 20-dimensional signed contrast A and a remaining 46-dimensional block.

In each matching pair of contrast coordinates put diagonal +1 first. From the Petersen solution Q, write the off-block of K=A+2M as Q in the ± swap eigenspaces (session 087). A is fixed by Q. If Q_ij=−Q_ji=±2 on R edges, the original pair-block a,b satisfies a=0, b=±2. Thus its two zeros link same-sign contrast coordinates. Off R, exactly one magnitude-four entry gives a,b both nonzero, whereas matching entries themselves are nonzero. Therefore the zero off-diagonal support of A is **two disjoint Petersen graphs**, not a twisted double cover.

The original 2×2 Seidel block between physical vertex pairs has no cross sum/contrast components. It is either all equal signs (if A_ij=0) or an alternating rectangle of signs (if A_ij=±2). Accordingly the sum block D is exactly

D = diag(−I+2B_+, I+2B_−),

where B_+,B_− are independent signed Petersen adjacency matrices. Every such D is compatible with the physical ±1 entries for *every* local Q solution. Its choices do not depend on orientation/sign details of Q.

Let W be the 26×20 sign matrix giving the shared outside-to-pair signs, including the bordered vertex. Let H be the symmetric zero-diagonal ±1 Seidel matrix of order26 on the outside vertices (including border). The remaining 46×46 block is

[ D       sqrt(2) Wᵀ ]
[ sqrt(2) W       H  ].

This block squares to 65I exactly iff

WᵀW=(65I−D²)/2,    HW=−WD,    H²=65I−2WWᵀ.

These equations plus entries specified above are necessary AND sufficient: combine with A²=65I and transform to physical coordinates. One can normalize the border by switching rows/columns so its signs all equal +1; in the outside block this simply multiplies individual rows of W by signs. The switched physical conference matrix de-borders to a conference Seidel. The contrast trade remains unchanged outside the 40 vertices. Thus a single successful global extension yields a trade for every local Q solution.

The first equation splits exactly into orthogonal Petersen shores (cross Gram zero). Each column has squared length26. Within a shore all off-diagonal Gram entries are ±2: a signed Petersen edge gives this from the diagonal term in D², and a nonedge gives it from its unique common neighbor. This is an exact signed two-shore near-Hadamard frame.

## Only fifteen further binary choices once W is known

D has spectral norm ≤7, so G=WᵀW=(65I−D²)/2 is positive definite. Thus W has rank20. Its orthogonal complement in R^26 has dimension6. On im W, H is forced by HW=−WD. Since H is symmetric the residual is an operator on ker Wᵀ. Its square equals 65I there, and its trace is zero since trace H=0 and trace D=0. Hence its plus and minus eigenmultiplicities are each three.

Let U be any 26×6 rational basis matrix for ker Wᵀ. Every symmetric candidate H has a unique representation

H=−WD G⁻¹Wᵀ + U L Uᵀ

with L symmetric 6×6 (D and G commute). Choose six row indices I so U_I is invertible. The principal block H_I fixes L uniquely; its diagonal is zero, and only 15 independent entries ±1 remain. Hence there are at most **2^15** completions for any such W, with a direct exact verification for each. Also every completion has

char_H(x)=det(xI+D)(x²−65)^3.

No statement of existence of W or H is made. But a search need not enumerate 264 Q classes or 325 outside edges simultaneously: the complete problem splits into two signed Petersen Gram dictionaries and a six-dimensional symmetric residual.

## Connections

Absolute-shtuka's local/global comparison becomes literal: all 264 local norm classes share one global extension question. The two orthogonal Petersen shores recall the historical square/triangular/hexagonal degree transition and the 3+1 signed tournament structure; the 6-dimensional residual is a paired tetrahedral contrast register. Neményi's support boundary and Hardy's deck distance now lead to a finite block certificate rather than an unrestricted edge hunt.
