# The dyadic Gilbreath driver reads the Newton coefficients of a prime-ending chord

Start from the [million-gap parity renewal test](https://github.com/eliottcassidy2000/math/blob/bd026b61d6a485373be562ff4578b88e357f26df/research/gilbreath-million-gap-coarse-parity-renewal-368-and-219-driver-certificates.md). The XOR of adjacent half-gap parity blocks is not yet the cleanest arithmetic object: half-gap parity itself is the difference of adjacent prime endings modulo four. Passing to these endings turns the driver band into an exact chord coefficient tensor.

Let p_i be the consecutive odd primes indexed from 3. At endpoint j and L=2^m with j≥2L, put s_i=(p_(j−i)−1)/2 mod 2 for 0≤i≤2L, and c_i=s_i+s_(i+L) for 0≤i≤L, in F₂. The chord c_i says whether the two named prime endings L indices apart agree. Define the binary Newton transform P(c)_r = Σ_(k≤r) binom(r,k)c_k. Then the length-L driver band is exactly
```
e_(L+r)(j)=P(c)_(r+1),  0≤r<L.
```
Indeed Lucas splits row L+r into two blocks, so the band is P applied to the XOR of the half-gap parity blocks. Their XOR at k is c_k+c_(k+1), and Pascal's identity gives the displayed formula.

## What the tensor actually reads

The band is zero exactly when the prime-ending chord is constant: the two length-(L+1) prime-ending words agree everywhere or are complementary everywhere. (They share one endpoint, which causes no contradiction.) For a general band the reconstruction is
```
c_i = c_0 + Σ_(r=0)^(L−1) e_(L+r)(j) binom(i,r+1) mod 2.
```
Hence weight at most k means at most k nonconstant Newton monomials on the address digits. The last monomial, of index L, acts only at the endpoint i=L. Each earlier monomial is a rank-one Boolean tensor by Lucas. Under *any* partition of the m address digits, the chord on 0≤i<L accordingly has flattening rank at most k+1.

Low flattening rank does not suffice in reverse, even jointly across every partition. Take c_i=1 exactly at i=0 on the cube 0≤i<L, and set c_L=1. Its cube tensor is the pure product ∏(1+x_d), where x_d is the d-th binary digit of i, so every flattening has rank one. Its band has L−1 ones, because every Newton coefficient with index 1,…,L−1 is 1 and the index-L coefficient is c_0+c_L=0. The all-zero chord has rank zero and zero band; the all-one chord has rank one and zero band. Thus even rank-one tensors can be at opposite extremes of the actual collar driver count.

For arbitrary binary prime-ending *words*, every chord is possible: choose s_0,…,s_(L−1) freely and use c_i=s_i+s_(i+L) recursively (s_L is already known when the last constraint determines s_(2L)). Exactly 2^L words realize each c and exactly 2^(L+1) words realize each driver band. Thus the chord test, including its shared endpoint, is exact but does not by itself enforce genuine prime adjacency. It identifies what must be ruled out arithmetically, and why a generic low-rank statement about the residue tensor cannot replace that bound.
