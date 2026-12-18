# An empty depth-selected hub bank is a collision of two near-threshold primes

For the fixed cap-291 hub, the number of empty depths up to X is **O(X/(log X)^2)**. This improves the [bounded critical-bank reduction's one-logarithm count](https://github.com/eliottcassidy2000/math/blob/51ad372152594e100dd1103086a8b38aa8f73f8b/research/gilbreath-hub-sparse-near-threshold-prime-bank.md). More generally, for each fixed r, the number of depths up to X with at least r distinct primes in that bounded critical bank is O_r(X/(log X)^r). The same bound applies to empty depths at which every sub-bank of size < r is compatible.

## From clocks to a fixed family of linear forms

Use the bounded critical bank K_m from the cited reduction: for all sufficiently large m, the full depth-m language is nonempty iff K_m is compatible. Its primes p satisfy p≤180m+1 and 0≤L_p−m<s_0 for an absolute fixed s_0. Here L_p is the maximum individual return length. The [exact mandatory-offset clock](https://github.com/eliottcassidy2000/math/blob/97d9112c5e8921cc5d35df01e1e93cdf74ef31e0/research/gilbreath-cap291-hub-five-blocks-exact-next-prime-clock.md) gives L_p=(d_p/M)p+O(1), where M=10010, each integer d_p is in [209,932], and the error is uniform. In particular each critical prime satisfies
```
d_p p = M m + c_p
```
for an integer c_p in a fixed finite set, independent of m. The exact constant term in the capacity formula is unnecessary.

For all sufficiently large m, **distinct critical primes must have distinct c_p**. Otherwise d_p p=d_q q forces p | d_q, impossible for large m. Now fix r pairs (d_i,c_i) from the finite set. In each residue class of m modulo the lcm of the d_i where all forms are integral, write m=a+bt. The candidates become r integer affine forms
```
p_i = (Mb/d_i)t + (Ma+c_i)/d_i.
```
Their roots are distinct precisely because the c_i are distinct. If any fixed content divides a form, it can take prime values only finitely often. A local obstruction likewise permits at most finitely many simultaneous prime values. Otherwise the standard upper-bound sieve for a fixed system of linear forms gives O(X/(log X)^r), e.g. [Green–Tao, restriction theory of the Selberg sieve, equation (1.8)](https://jtnb.centre-mersenne.org/item/10.5802/jtnb.538.pdf). Summing over finitely many form systems proves the estimate. An empty K_m has at least two primes since each member is individually permissive. More generally, an empty K_m with |K_m|<r would itself be a forbidden smaller incompatible sub-bank.

## Fixed, sufficiently separated clusters

Fix integers h_1<...<h_k with pairwise spacing at least s_0. The number of m≤X with **all** m+h_i empty is O_h(X/(log X)^(2k)). Indeed the critical prime banks at these depths are disjoint: one L_p cannot belong to two of the half-open intervals [m+h_i,m+h_i+s_0). Choose two primes from each and apply the same argument at common m, absorbing M h_i into c_p. Distinct selected primes again have distinct shifted constants for large m. No analogous additional power for adjacent depths is obtained by this proof: those can share a prime.

The sieve runs on **primes acting as guards**, not on the endpoints of observed prime runs. This gives neither a lower bound on exceptional depths nor any prime realization or general Gilbreath claim. It applies to any fixed equal-advance word system that has the same bounded-core reduction and a finite affine-slope capacity law.
