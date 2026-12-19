# The exact skew-rank spectrum of a cyclic orbit with minimal ties

Use the [named cyclic sheet graph](https://github.com/eliottcassidy2000/math/blob/0fe0f4d2240ebad9ec047a79c5f5646d4d17ae96/research/absolute-shtuka-return-eigenorbit-packets-spectral-repair.md) of an eigenorbit. For an odd orbit of size \(n\), any translation-invariant tournament has rational skew rank \(n-1\). For a dyadic orbit of size \(n=2^h\), \(h\ge2\), tie exactly the compulsory antipodal pairs. Then the possible skew ranks are precisely
\[
 n/2,\ n/2+2,\ \ldots,\ n-2 .
\]
In fact one may independently switch every lower non-real dyadic Fourier order on or off. The primitive order always survives; the constant and order-two modes never do.

Let \(s(d)\in\{-1,0,1\}\) encode the orientation of the difference \(d\), with \(s(-d)=-s(d)\). The skew circulant is diagonalized by evaluating \(P(X)=\sum_d s(d)X^d\) at the \(n\)-th roots of unity. Odd case: modulo 2 the matrix is \(J+I\), which has rank \(n-1\); the constant vector supplies an exact kernel in characteristic zero.

For the dyadic case, the polynomial for a primitive root is \(X^{n/2}+1\). In the remainder of \(P\) modulo that polynomial the coefficient at \(n/4\) is \(s(n/4)-s(3n/4)=2s(n/4)\ne0\). Thus all \(n/2\) primitive modes survive. The trivial and order-two evaluations vanish by skew symmetry. Every remaining order \(2^k\), \(2\le k<h\), contributes either all \(2^{k-1}\) of its conjugate modes or none.

To attain any subset of those lower orders, start with \(s(d)=1\) for \(0<d<n/2\), and \(-1\) in the other half. Decompose into the disjoint layers \(v_2(d)=r\), \(0\le r\le h-2\). Each layer separately is antipodally antisymmetric, hence initially contributes only to primitive order. For a chosen lower order \(2^k\), replace just the layer \(r=k-2\): give \(d=2^ru\) with \(u\) odd the sign +1 for \(u\equiv1\pmod4\) and −1 for \(u\equiv3\pmod4\). Its support function has period \(2^k\) and changes sign after a half-period, so its Fourier support is precisely order \(2^k\): on that period there are only the two nonzero entries at the quarter points, yielding a nonzero difference for each odd mode. Different lower orders use different layers. The rank is therefore \(n/2\) plus an arbitrary subset sum of \(2,4,\ldots,n/4\), which is exactly the claimed spectrum.

Exhaustive evaluation by integral cyclotomic remainders for \(n=4,8,16,32\) gives these whole spectra. The rank is a property of the sheet graph, not the rank of the descended lattice or a Frobenius repair cost.
