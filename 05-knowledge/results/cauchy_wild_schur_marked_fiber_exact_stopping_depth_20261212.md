# Exact finite stopping depth for a marked wild root fiber

2026-12-12. [Ramanujan's Cayley–Smith parametrization](ramanujan_wild_schur_marked_fiber_cayley_smith_count_20261212.md) counts all roots of a given seed at each finite depth once an integral root \(T\) is known. It also separates the roots that **actually extend** from transient finite roots, with an exact and sharp stopping depth.

Use Ramanujan's integral linear map \(M_T(W)=(W^*+W,WT+TW-W,We)\), where \(Z=2W\) is the Cayley parameter. Let \(d\) be its nullity over \(\mathbb Q_2\), \(a_i\) its nonzero Smith valuations, and \(a=\max_i a_i\) (zero for an empty list). At precision \(2^N\), exactly \(2^{(N-1)d}\) same-seed roots extend to integral roots. The fraction of the entire finite fiber that extends is
\[
2^{-\sum_i\min(a_i,N-1)} .
\]
A depth-\(N\) root extends exactly if it extends to depth \(N+a\). More precisely, the image of depth \(N+h\) in depth \(N\) has size
\[
2^{(N-1)d+\sum_i \min\{N-1,\max(a_i-h,0)\}} .
\]
These statements are for one fixed integral target and a known integral root. They do not assert that searching just this deep always decides existence when no integral root is known.

In a Smith frame the free coordinates of \(W\bmod2^{N-1}\) can be arbitrary. A constrained coordinate at depth \(N+h\) is divisible by \(2^{\max(N+h-1-a_i,0)}\). Reduction to depth \(N\) gives the displayed count. At \(h=a\), all constrained coordinates vanish after reduction and we can set them exactly to zero, retaining the same reduced root because the Cayley map commutes with reduction. Conversely every integral parameter reduces to a parameter with vanishing constrained coordinates. For \(N\ge2\) and \(a>0\), a coordinate of valuation \(a\) gives a nonzero transient image at \(h=a-1\), proving sharpness.

**An exact four-coordinate example.** Take two unimodular symplectic planes \(E,F\), a primitive balance vector \(e\in E\), and
\[
 T|_E=0,\qquad T|_F=(1+2^a)I,\qquad a\ge1.
\]
This is admissible and the target is \(T-T^2\). The diagonal blocks of a Cayley parameter \(W\) are forced zero by the unit coefficients \(-1\) and \(1+2^{a+1}\). The skew-adjoint equation determines one off-diagonal block from the other. Writing the free block as \(E\to F\), the condition \(We=0\) kills its first column in a basis starting with \(e\), leaving two entries. Both are read by the coefficient \(2^a\) in the anti-intertwining equation. Thus the fixed seed has a unique integral root but \(2^{2\min(a,N-1)}\) finite roots, and the excess can persist for any prescribed delay before deeper reduction wipes it out.

This is a realized finite wild chart, not a random-target acceptance law or an absolute shtuka. The current archive methods apply directly: keep the marked seam, separate true kernel freedom from finite defect, and pay the Smith valuation before passing from a finite packet to an integral object.
