# Two corner clocks on every regular tournament differ by one marked direction

[Hardy's doubly regular formulas](hardy-doubly-regular-tournament-two-clock-smith-laws.md) extend to a structural result for **any** regular tournament. The forward Gram clock and directed-return Hankel have the same absolute determinant after truncating to the cyclic rank. At every prime and every exponent threshold, their counts of surviving Smith factors differ by at most one. Moreover one explicit scalar from the marked minimal polynomial confines all primes at which their spectra can differ.

Let A be the adjacency of a regular tournament on n=2k+1 vertices, e the marked vertex, and r the rational cyclic rank. Write B=[A^i e] and C=[(A^T)^i e] for 0<=i<r. The clocks are G=B^T B and H=C^T B. Because A^T=J−I−A and A commutes with J, for each i
```
(A^T)^i e = (−I−A)^i e + s_i·1,
s_i = (k^i−(−k−1)^i)/n in Z.
```
The integrality uses k≡−k−1 mod n. The columns (−I−A)^i e equal B U for a unimodular integral triangular U (diagonal signs (−1)^i). Thus
```
H = U^T G + s [1,k,...,k^(r−1)] .
```
This is the single rank-one correction, with its actual marked row retained.

## Determinant and local interlacing

Both rational cyclic spaces coincide: each contains the projection 1/n onto constants, since k is a simple eigenvalue of the regular tournament. For justification, on the zero-sum space A+A^T=−I implies every eigenvalue there has real part −1/2, distinct from k. Then the displayed relation puts C in the span of B, and the same argument interchanges them. Also A is normal, hence C^T C=B^T B by commuting A with A^T and transposing scalar matrix elements. Writing C=B R over Q gives det(R)^2=1, and therefore |det H|=det G.

At a prime p fix j>=1. For a matrix W over Z_p, reduce the module L={x:Wx lies in p^j Z_p^r} modulo p, keeping its image in F_p^r. The dimension of that image counts Smith valuations at least j. Adding u v^T to W preserves the condition on L∩ker(v^T), whose image loses at most one dimension: if v^T is nonzero on L, choose x0 in L with minimum v_p(v^T x0) and subtract an integral multiple of x0 from every other x in L to land in the kernel. This bounds the loss in either direction by one, using the reverse rank-one change for the other inequality. Apply the statement after undoing U^T. A determinant comparison alone gives no such per-threshold control.

## Exact lattice obstruction

Let f(X) be the monic minimal polynomial of A on the cyclic span of e−1/n·1. It is integral (it divides the monic integral characteristic polynomial over Q) and has degree r−1. Then
```
f(A)e = f(k)/n · 1.
```
Put m=|f(k)|/n, a positive integer because the left side is integral. An integral polynomial of degree <r that sends e to a multiple of 1 must be an integral constant times f, by minimality and monicity. The same argument works over Z_p. Hence 1 belongs to the forward Z_p module exactly when p does not divide m. The same is true for the backward module (use the triangular change on the zero-sum space, or the analogous polynomial). For p not dividing m the rank-one identity shows the two cyclic lattices coincide, so H and G have identical local Smith factors. If p divides m and n>=3, they really are different lattices: (A^T)e=1−e−Ae would force 1 into the forward lattice if the backward lattice were contained in it. This does not assert different spectra at every such prime.

For a doubly regular tournament f(X)=X²+X+(t+1), so m=t+1. This recovers exactly the candidate primes in Hardy's formulas and retains the Paley-seven distinction without invoking any particular orientation model. The result concerns corner reads, not Hamilton-path attainability in Chan–Pak.
