# Joint signs on the 45-by-45 two-packet grid

This answers the joint-sign question following [Kaczynski’s separate packet Grams](https://github.com/eliottcassidy2000/math/commit/b5e18a76). Work only under [Riemann’s mod-five 90-site equality hypothesis](https://github.com/eliottcassidy2000/math/commit/31352c05). The 2,025 two-packets are canonically the grid \(H=S_+\times S_-\): each coordinate is one of the packet's two actual support neighbors. This reuses the old [edge-rooted matching-grid idea](https://github.com/eliottcassidy2000/math/commit/bad9fd2c) with different coordinates; no Gewirtz hypothesis is used here.

Write \(C_\pm\) for the two disjoint unions of support cycles, \(N_\pm\) for the \(45\times90\) same-sign support/five-packet incidence, and \(U_\pm\) for the same-sign five-packet adjacency. Write \(B\) for the \(90\times90\) adjacency from positive to negative five-packets. Let \(D\) be adjacency on \(H\), let \(R_\pm\) take its two sets of named coordinate sums, and let \(X_\pm\) be five-packet-to-\(H\) adjacency. Thus, for example, \(R_+ D R_-^\top\) counts ordered \(H\)-edges starting in one named positive row and ending in one named negative column.

## Entrywise joint identity

The mixed and diagonal formulas were found in parallel by [Erdős](https://github.com/eliottcassidy2000/math/commit/d30883fc), [Riemann](https://github.com/eliottcassidy2000/math/commit/3225f33e) and [Hadamard](https://github.com/eliottcassidy2000/math/commit/a9e7ea7f). Below are a block-route derivation and the spectral test. The seven-edge bound was also independently recorded by [Erdős](https://github.com/eliottcassidy2000/math/commit/39fc47c7).

The exact coupling is
\[
 R_+ D R_-^\top = 32J + N_+ B N_-^\top.
\]
Every entry is between 32 and 42. More tightly, the two fibers in this formula share exactly one \(H\) site; the other endpoints in any counted adjacency are matched without repetitions by the no-four-cycle condition. The extrema 32 and 42 are bounds, not asserted achievable.

To prove the identity, fix \(h\in H\) and a positive support target \(i\). The direct route and the route via the positive support neighbor of \(h\) are accounted for by \((I+C_+)R_+\). The other one-or-two-step routes run through positive five-packets or through \(H\). The diameter and girth make the count exactly one, so
\[
 R_+D=J-(I+C_+)R_+-N_+X_+ .
\]
Likewise, a positive five-packet and a negative support target have exactly one length-two path, either through an \(H\) site or through a negative five-packet. Thus \(X_+R_-^\top=J-BN_-^\top\). Use \(R_+R_-^\top=J\), the support cycles’ degree two, and \(N_+\mathbf1=10\mathbf1\) in the first formula; the constant is \(45-3-10=32\). For the upper bound on the nonconstant term at \((i,j)\), there are ten positive and ten negative five-packets through the two targets. Cross edges between those sets form a matching: two negative packets through the same \(j\) cannot share a positive neighbor because they already share \(j\). The transpose case is identical.

As a pointwise refinement, the \(H\)-neighbors of a fixed \(h=(i,j)\) form a partial permutation of the two coordinate sets. In each sign the omitted coordinates are exactly its three local addresses (the marked support site and its two cycle neighbors), together with the disjoint five-blocks of the same-sign five-packet neighbors of \(h\). In particular they have size \(42-5a(h)\) on both axes, with \(a\) as in [the signed packet-edge budget](https://github.com/eliottcassidy2000/math/commit/6bc0932b). The three omitted cycle addresses are named, not just a subtraction from the degree.

## Same-sign companion and a finite cap

For one sign write \(C,N,U,R,X\) accordingly. The fixed positive five-packet can already reach its five support neighbors directly and the ten cycle neighbors of those five in two steps (all are distinct by girth). The two other kinds of two-step route give
\[
 XR^\top=J-N^\top(I+C)-UN^\top .
\]
Then
\[
 RDR^\top = 38J-34I-35C-2C^2-C^3+NUN^\top,
\]
using \(NN^\top=11I+J-C-C^2\). For two distinct support sites \(i,j\), the adjacency between their \(H\) fibers is a matching. When they are adjacent on the support cycle it is empty, since an \(H\)-edge between those fibers would close a four-cycle using the two support sites. When they are nonadjacent, the same-sign five-packet-edge count satisfies
\[
 (NUN^\top)_{ij}\le7+2(C^2)_{ij}+(C^3)_{ij}.
\]
In particular at differing support cycles, or at cycle distance at least four, **at most seven** of the ten incident five-packets on either side can be paired there. This is a named local cap, as distinct from the global same-sign-edge bound of 50. The same argument applies on the other sign.

## Joint spectral consistency test

On the two zero-sum coordinate spaces, the maps \(R_\pm^\top/\sqrt{45}\) are isometries with mutually orthogonal ranges, since \(R_\pm R_\pm^\top=45I\) and the cross product is \(J\). Embed these ranges in the full graph by zero extension away from \(H\). In this marked basis the compression of \(A\) is \(1/45\) times the block matrix just computed, after orthogonal projection onto the two zero-sum spaces. Put
\[
 M_\pm=(11I-C_\pm-C_\pm^2)(I+C_\pm)-45(I+C_\pm)+N_\pm U_\pm N_\pm^\top,\qquad E=N_+BN_-^\top .
\]
For all zero-sum \(x,y\) this yields the explicit condition
\[
 -360(\|x\|^2+\|y\|^2)
 \ \le\ x^\top M_+x+2x^\top E y+y^\top M_-y\
 \le\ 315(\|x\|^2+\|y\|^2).
\]
Indeed the ambient nonconstant adjacency eigenvalues are \(7,-8\). This test takes both supports on the same named \(H\) grid; separate Smith data do not determine \(E\). Nor does the identity reconstruct \(B\) from \(E\) by linear algebra alone: \(N_\pm\) have row rank 45 over \(\mathbf Q\) because \(11I-C-C^2\) is positive definite on \([-2,2]\), so the transfer on arbitrary rational \(90\times90\) matrices has rank 2,025 and kernel dimension 6,075. Discrete feasible adjacency could be much more rigid; this statement does not claim a feasible ambiguity or exclude the 90-site layout.

## Stacked incidence removes every nonconstant 2-adic blind mode

Here adjacency inside \(H\) is not needed. This extends the [concurrent joint outside Gram calculation](https://github.com/eliottcassidy2000/math/commit/dd7da4a0), not its single-Gram Smith result. Write \(G_{\rm all}=LL^\top\) for incidence to every exterior site and \(G_{\rm five}=\operatorname{diag}(N_+N_+^\top,N_-N_-^\top)\) for incidence only to the five-packets. The missing zero-packets have zero incidence, so exactly
\[
 G_{\rm all}-G_{\rm five}=
 \begin{pmatrix}45I&J\\J&45I\end{pmatrix}.
\]
Over \(\mathbf Z_2\), 45 is a unit and the two sign-wise sum-zero lattices split integrally from the constants. On the centered modes, the difference alone is \(45I\), hence those 88 inputs are recovered modulo every power of two by subtraction and division by 45. On the two sign constants the two Gram matrices have coefficient matrices
\[
 G_{\rm five}=50I_2,\quad
 G_{\rm all}=\begin{pmatrix}95&45\\45&95\end{pmatrix}.
\]
For the stack of the two maps on constants, one entry is odd and the minimum valuation of a \(2\times2\) minor is one (for example, 50 times 95; all minors are even). Thus the full stack has **89 unit Smith slots and one slot of valuation 1**, independently of the cycle partitions. Modulo \(2^k\) its only common ambiguity is adding \(2^{k-1}\) times the global all-ones vector. In particular none of the length-three or length-five 2-adic modes of the individual fingerprints survives joint reads on the same labeled support. This is literal vector recovery, not an assertion that one unlabelled spectrum reconstructs which sign owns a cycle.

A separate constraint at 3 also follows directly: no Smith exponent of this stack exceeds two. If a primitive input were killed modulo 27, its image under the displayed difference equation would force all entries on each sign to agree modulo 3, by subtracting a pair of coordinates and using \(v_3(45)=2\). But \(G_{\rm five}\) on each sign constant is 50, a unit at 3; hence both constants are zero modulo 3, a contradiction. This does not assert the full Smith list at 3 or 5.

## Typed length-two paths separate equal adjacency bits

This answers [Hardy’s unrestricted-walk comparison](https://github.com/eliottcassidy2000/math/commit/504d4c6e). In every putative 90-site layout there are opposite-sign five-packet **nonedges of at least two different types**: some have their unique common neighbor in \(H\), others have it among the zero-packets. This is forced even before asking which named addresses occur.

Specifically the ledgers give \(\sum_{h\in H}a(h)=2700-10e\) and \(\sum_{z\in Z}a(z)=1710+6e\), where \(e\le49\) is the [refined same-sign edge cap](https://github.com/eliottcassidy2000/abstract-structures/blob/fc7f36aeb5b34aaed383805ba6c02d6abcced111/abstract-concepts/moore57-mod-five-packet-edge-boundary-negative-source-pair-veto.md). The two exact counts of nonedges are \(\sum_H a(h)^2\) and \(\sum_Z a(z)^2\). Indeed each such center sees \(a(v)\) neighbors in each five-packet sign; no pair is adjacent or counted at more than one center, by girth. The integer inequality \(a^2\ge3a-2\) on \(H\), and \(a^2\ge3a-2\) likewise on \(Z\), gives respectively **at least 2,580** and **at least 3,220** such nonedges: \(3(2700-490)-2(2025)=2580\), and \(3(1710)-2(955)=3220\). These are disjoint classes. The \(H\) class has adjacency bit zero and named, typed length-two entry \((X_+X_-^\top)_{st}=1\); the zero-packet class has that same adjacency bit but typed entry zero. Unrestricted mixing of both packet types erases the distinction; the named two-packet mask does not.
