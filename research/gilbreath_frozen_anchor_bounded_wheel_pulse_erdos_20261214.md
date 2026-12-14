# A bounded wheel surrogate can retain the actual prime anchor and fail forever

**PROVED for wheel-screened integer sequences, not for primes.** For every finite prime prefix containing 2 and 3 and every finite wheel, there is an increasing integer sequence extending that exact prefix such that:
- No new entry is divisible by any wheel prime.
- The raw gaps are bounded and eventually constant (and even after the first gap).
- The absolute-difference left wall has an odd value greater than one in every sufficiently late window of some fixed length. In fact its eventual time period is a power of two.

This answers a limitation not addressed by the [actual consecutive-prime all-hot translated triangles](https://github.com/eliottcassidy2000/math/commit/3b781d6699eec865c7d975c445860757b2d56bf5): here the anchor stays fixed, but actual primality is deliberately weakened. The cue is [Fermat's frozen-start wheel obstruction](https://github.com/eliottcassidy2000/math/commit/c9c31c3f199a378792a555faa5496e970a28820f). The exact dyadic period uses the distinction between finite spatial fronts and periodic rings in [Weil's inverse trace result](https://github.com/eliottcassidy2000/math/commit/d944c66fe3004c0a255357b5c3fc8b0115acbb42).

## Construction and the inverse bound

If the last prescribed prime does not exceed every wheel prime, append a single bridge entry P that is prime and larger than the wheel primes and the prescribed prefix; otherwise take P to be the last prescribed prime. This bridge need not be the next consecutive prime. Write g_0,…,g_k for the raw gaps up to P, with g_0=1. Every subsequent gap is a constant C, an even multiple of the wheel product. All appended integers after the bridge (if any) are P+jC and avoid the wheel primes. Choose C−g_k>2^k. Set u(t,j) to be the difference array started at row Dg (the second difference row from the integer sequence). It has u(0,k)=C−g_k=:M, with zero at every site to its right. This right edge stays M forever and everything further right stays zero.

Let y(t)=u(t,0). The identity u(t+1,j)=|u(t,j+1)−u(t,j)| implies the reverse inequality u(t,j+1)≤u(t+1,j)+u(t,j). Induction gives
```
M = u(t,k) ≤ Σ_(i=0)^k binom(k,i) y(t+i).
```
If k+1 consecutive left values were at most 1, this would force M≤2^k. Thus each such time window contains a violation. Its value is odd: the raw gap row has only one odd site, at j=0, and reducing difference modulo 2 is adjacent XOR, which keeps this pattern. More generally an eventual ceiling B on the left would imply M≤2^k B. The factor 2^k is sharp even in an odd-wall, eventually even gap row: use g_j=2^j for 0≤j≤k+1 and keep g_j=2^(k+1) afterward. Then Dg at sites 0,…,k is 1,2,…,2^k with zero tail, a fixed difference row. This sharpness example is for the inverse bound, not for arbitrary prescribed prefix or wheel.

## The dyadic clock

Site k is constant. If the next site to the right is eventually periodic with period L, sample the present site every L steps after that onset. It evolves by iteration of one composition of maps h↦|h−e| on a bounded integer interval. Any recurrent orbit of this map is a finite line isometry: each pair distance can only decrease under one step, so over a full return all distances stay equal. The permutation of that finite orbit is therefore identity or reflection. Thus a sampled orbit eventually has period one or two, and the entire site's time trace eventually has period dividing 2L. Induct from k: the left temporal period divides 2^k.

The construction's cap depends on the length of the frozen prefix; it does not satisfy a prescribed small cap. It also cannot keep genuine primality beyond the prefix: a nonconstant integer arithmetic progression eventually hits multiples of untested primes. The result rules out a certificate using only a finite true prefix, a finite wheel, and boundedness of unspecified magnitude. It does not refute a theorem using arithmetic estimates on actual primes or the true prime-3 left wall.
