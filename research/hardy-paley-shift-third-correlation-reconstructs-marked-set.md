# Third-order Paley shift data reconstructs the marked set

[Euler's covariance identity](https://github.com/eliottcassidy2000/math/blob/c4a75074cb7859f86fbdc749c32bbdbc606b7c28/research/euler-gilbreath-paley-ramp-full-autocovariance.md) says that, at p≡3 mod 4, a full second-order lag read sees exactly the cyclic overlap profile of the old admissible set. That level loses information. A full **third-order** lag read recovers any marked set up to translation, for **every odd prime**, regardless of the residue of p modulo 4.

For a nonempty set A in F_p and the nonzero nonsquares C put F_A(h)=|{x∈A : x+8h∈C}|. Give the observer all ordered lag pairs
```
T_A(u,v)=Σ_h F_A(h) F_A(h+u) F_A(h+v).
```
Then T_A=T_B iff A and B are translates. This is a finite combinatorial observation about the Paley shift count, not a statement about unknown seeds, actual prime starts, or rational rank.

## Why the third read suffices

Use the ordinary discrete Fourier transform, with the exponent sign fixed once. For a nonempty proper subset X of F_p its Fourier coefficient at every nonzero frequency is nonzero. Otherwise the polynomial Σ_(x∈X) z^x, of degree ≤p−1, vanishes at a primitive p-th root. The minimal polynomial 1+z+⋯+z^(p−1) forces all p coefficients to be equal, a contradiction. The nonsquare indicator has this property. Writing F_A as a cross-correlation and reindexing by 8 shows that all its Fourier coefficients are nonzero whenever A is nonempty and proper. Its frequency zero is positive.

Taking the two-dimensional transform of T_A in the lags gives the product of the three Fourier coefficients at u, v and −u−v (with frequencies now used as indices). If two T reads agree, the (0,0) product gives equal zero coefficients. In the proper, nonempty case the ratio R between the Fourier coefficients satisfies
```
R(0)=1,     R(u)R(v)R(−u−v)=1.
```
Set v=0 to get R(−u)=1/R(u). Therefore R(u+v)=R(u)R(v). Such a character of F_p is a translation phase. This translates the shift-count function, and division by the nonzero nonsquare coefficients translates A itself. Full sets and empty sets, if allowed, are immediately identified by the zero coefficient of the shift count from the (0,0) product. The reverse implication follows by changing the summation index h.

## Explicit second-order failure

In F_47 take the direct sums with C_0={0,1,3}, D={0,10,22}:
```
A=C_0+D={0,1,3,10,11,13,22,23,25},
B=C_0−D={0,1,3,25,26,28,37,38,40}.
```
Their ordered difference multisets agree by convolution, since D−D is unchanged by negating D. These sets are neither translates nor reflected translates (the cyclic sequences of gaps disagree up to rotation and reversal). Thus their full Paley covariances agree. Their shift-count cubes already differ at the zero lag pair:
```
Σ_h F_A(h)^3=5205;    Σ_h F_B(h)^3=5175.
```
The cubic distinction does not require labeling the sum factors; the example's ambient translation is precisely the ambiguity left by the full third read.
