# The missing bit of prime-counting error

This is a discrete RH criterion, not a proof of the needed bit estimates. It joins [the half-trace at all depths](../half_trace_moore_full_dyadic_envelopes_20261209/README.md) to the older [prime-area criterion](../rh_prime_area_mobius_quartic_20261208.md) and [Hankel/prime-knot criterion](../rh_nine_fourths_sparse_hankel_prime_knots_20261208.md). Here the quantity is the unsmoothed prime-counting error, not a zero sum.

## An integer baseline that needs no real-number rounding oracle

For each integer n≥3 put k=floor(log2 n), w=(n−2^k)/(n+2^k), and
\[
 P_k(t)=2\sum_{j=0}^{k-1}\frac{t^{2j+1}}{2j+1},\qquad
 U_n=kP_k(1/3)+P_k(w)+(k+1)9^{-k}.
\]
All these numbers are rational, and k is obtained from the binary length of n. The logarithm expansion on 0≤t≤1/3 bounds the omitted tail by (3/4)9^-k, so log n≤U_n≤log n+(k+1)9^-k. Define
\[
 \rho_n=4^{-k}\left\lfloor \frac{4^k}{U_n}\right\rfloor,\quad
 B(n)=\left\lfloor\sum_{j=3}^n\rho_j\right\rfloor,\quad
 E(n)=\pi(n)-B(n).
\]
Then 0≤rho_n<1. Also
\[
 0\le1/\log n-\rho_n\le(k+1)9^{-k}+4^{-k}.
\]
Summing by dyadic blocks bounds the total rounding error by 81/49. The integral test for the decreasing function 1/log t and the final floor show \(|B(n)-\int_3^n dt/\log t|<4\). Thus E differs from \(\pi-\operatorname{li}\) by a bounded constant and has the exact discrete speed limit \(|E(n+1)-E(n)|\le1\). Indeed each of pi and B increases by zero or one. This is a deterministic integer/dyadic ledger, not a claim about efficient large prime counting.

## The bit really is the one the doubled reports miss

At any integer knot and positive power of two W, form two marked numerators
\[
 X=E+W,\quad Y=\pi+B,\quad X+Y=2\pi+W,\quad X-Y=W-2B .
\]
Modulo 4W the comparison (X,Y)→(X+Y,X−Y) forgets exactly the pair of simultaneous shifts (2W,2W): if its output is zero then Y=−X and 2X=0. Thus the two doubled rails recover X modulo 2W and leave exactly its next bit undetermined. The missing bit is
\[
 \beta_W(n)=\left\lfloor\frac{(E(n)+W)\bmod 4W}{2W}\right\rfloor \in\{0,1\}.
\]
Here residues are least nonnegative. It is zero precisely in the disjoint bands [−W,W−1]+4W Z. Equivalently it is the high bit of the **half sum of the two marked numerators**, taken before reduction loses that bit. Dividing a residue already reduced mod 4W does not recover it. This is the count analogue of the normalized half trace; it is an exact algebraic dictionary, not a spectral realization.

Viewed in isolation this is a one-bit ambiguity at each knot. If instead one has the entire lower-residue time series and an anchored unit-speed lift, sequential unwrapping can recover it. The reason to expose the bit is to permit much sparser checkpoints without asserting an unmarked modular estimate has controlled the height.

## One bit per square is equivalent to the sharp RH-scale bound

Let W_m=2^c pow2ceil(m(1+floor(log2 m))) for integers m≥2, c≥0, where pow2ceil is the least power of two at least its argument. The widths are nondecreasing and are of order m log m with c fixed. Then the following is equivalent to RH:
\[
 \text{There exists an integer }c\ge0\text{ such that }\beta_{W_m}(m^2)=0
 \text{ for every }m\ge2.
\]
The analytic input is only the classical [von Koch prime-counting criterion](https://www.aimath.org/WWN/rh/rh.pdf#page=19), \(E(n)=O(\sqrt n\log n)\); the original source is [von Koch's paper](https://doi.org/10.1007/BF02403071). If RH holds, choose c large enough that every square lies in its central band. Conversely at n=4 the error is already central. Between squares the error can move by at most 2m+1. At a new square the previous central band fits in the new central band, and the gap to either neighboring zero-bit band is 2W_(m+1)+1, larger than 2m+1. Hence a zero bit at the new knot forces the same central band, not an alias. Induction gives the bound at the squares; the same speed limit extends it to all integers and then all real x.

One can thin the checkpoints further. On each dyadic shell [2^j,2^(j+1)] for j≥2, set W=2^c pow2ceil(2^ceil(j/2)(j+1)), sample integer knots at step W (include both ends), and anchor at 4. The same argument is exact, with O(2^(j/2)/j) probes per large shell for fixed c. The worst-case scale cannot be improved in this unit-speed model merely by throwing away checkpoints: in a gap of length g an integer tent of height floor(g/2) and the identically zero walk agree at both ends. This is an information limit for arbitrary walks, not a lower bound on algorithms using the arithmetic of actual primes.

The bit criterion changes *what has to be certified*. It does not establish that the actual prime bits are zero. Arithmetic must supply that missing information; the seam only removes the ambiguity once the bit has been read.
