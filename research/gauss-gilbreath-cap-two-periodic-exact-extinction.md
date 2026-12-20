# Exact extinction clock on the cap-two ring

This applies to the residual alphabet {0,1,2} after [the cap-six cooling step](https://github.com/eliottcassidy2000/math/blob/961bb19c0fe2825b1c59a64fcb36b9fd3fdb0c2c/research/gauss-gilbreath-cap-six-height-three-all-cones-cutoff.md) and uses [Cauchy's parity split](https://github.com/eliottcassidy2000/math/blob/c4e795bf043a6b6b3028dd1444fb3fdc013219fc/research/cauchy-gilbreath-cap-six-ternary-cooling.md). It is a periodic/local-tiling result, not periodicity of actual prime gaps.

On a ring of N sites, let D=I+shift over F2 and let `ell(v)=min{j≥0:D^j v=0}`, infinity if that never happens. For a ternary board x:
* If any x_i is odd, the exact time for the whole absolute-difference array to reach zero is ell(x mod 2).
* If all x_i are even, the exact time is ell(x/2).

Indeed parity evolves by D. If it vanishes at positive time j, the preceding nonzero parity lies in ker D, which consists only of the constant words. Thus at time j−1 every site is odd and hence literally 1. The next row is zero, not just even. The all-even layer is binary XOR after dividing by 2 and stays in that layer. In particular on period N=2^k the maximum clock is exactly N, not 2N; a singleton 1 or 2 is sharp.

There is an exact deadline census. Put q=2^v₂(N). For 0≤j≤q let K_j=ker D^j. The number of boards reaching zero by time j is
```
  |K_j| + Σ_(v∈K_j, v≠0) 2^(N−wt(v)).
```
For j≥q it stabilizes: all other boards never vanish. To compute the census on q slots, every v∈K_j is q-periodic, since D^q=I+shift^q. If v0 is its period-q block, its weight is (N/q)·wt(v0). On q slots, identify with F2[z]/(z+1)^q. Then K_j consists exactly of polynomials divisible by (z+1)^(q−j), with dimension j and ordinary coefficient weight. In particular K_q is all q-bit masks, and the total number ever cooling is exactly
```
 (1+2^(N/q))^q − 2^N + 2^q.
```
The subtraction removes the all-even masks initially overcounted in the parity formula; only the 2^q eventually-zero binary words are restored. For N=q the total is 3^N, as required.

Local corollary: if a finite portion of the cap-two row agrees with a q-periodic ternary board on q+1 consecutive sites, its depth-q apex is zero. If a region has an entire periodic copy, every depth-q cone contained in it vanishes; no assumption about the external seam is needed. The lightcone containment is essential. A long merely parity-periodic region suffices too *if the period-q parity on that cone is not zero*. In that case take its finite extinction index ell≤q; the corresponding intermediate row in the cone becomes identically zero, which then forces the later apex. Zero parity alone does not give the same conclusion without transport of the height-two bits.

This gives a precise separator test in response to [Fermat's Rule 172 comparison](https://github.com/eliottcassidy2000/math/blob/ca73c160405aea526d26459d14002f0c8195a4ef/research/fermat-rule172-exact-chamber-stopping-time.md): the separator here is an all-odd slice across the lightcone, rather than a pair of zeros along the edge. It does not establish how frequently such a slice occurs on actual primes.
