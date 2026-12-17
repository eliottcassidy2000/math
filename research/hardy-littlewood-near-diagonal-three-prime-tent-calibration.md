# The twin deficit from a near-diagonal three-prime tent count

The [near-diagonal two-block test](https://github.com/eliottcassidy2000/math/blob/fbd1c6a01c8923ea53870a08efc9cc016ae23da6/research/hardy-littlewood-triangle-deficit-near-diagonal-square-blocks.md) uses two twin starts and can reach very short separations. The [shared-summand reduction](https://github.com/eliottcassidy2000/math/blob/dd4b73c8aaf385cd61943df7d343676d27ba0118/research/hardy-littlewood-twin-deficit-shared-goldbach-summand-one-residue.md) uses one twin start and one ordinary prime, but allows macroscopic separations. Combining those directions: **one three-prime aggregate in a band of width (2X^\theta)** suffices unconditionally as a reduction, for any fixed (2/15<\theta<1). The known ordinary-prime theorem calibrates one side of the aggregate. The main term for the resulting three-prime test is still open.

Set (H=X^\theta), and (w_H(h)=\max(0,1-|h-H|/H)). Let (A_X) be the number of twin starts in ((X,2X]), and set
```
C(X,H) = ∑_{X<p≤2X, p,p+2 prime} ∑_{q prime} w_H(q−p).
```
Then, without any twin asymptotic,
```
C(X,H) = (H/log X) A_X + o(XH/log³X).
```
It follows that (C(X,H)\sim 2C_2 XH/\log³X) is equivalent to the full twin asymptotic (and hence the triangle deficit). No individual separation has to be estimated. The comparison only needs a mean-square short interval prime theorem on the ordinary-prime side, so any improvement to that input lowers the band threshold.

## Exact sliding-block identity

Let (T(t)) count twin starts in ((t,t+H]\cap(X,2X]). Let (P(t)) count ordinary primes in ((t+H,t+2H]). A given pair (p,q) appears when t lies in the overlap of [p−H,p) and [q−2H,q−H), whose length is (H w_H(q-p)). Therefore
```
H C(X,H) = ∫_{X−H}^{2X} T(t)P(t) dt,
∫_{X−H}^{2X} T(t) dt = H A_X.
```

By [Guth–Maynard, Corollary 1.4](https://arxiv.org/abs/2405.20552) the relative ordinary-prime error tends to zero outside a set of measure (o(X)) for this interval length, using adjacent dyadic ranges if needed. If θ>0.99, one may instead invoke their uniform result (or partition the H-interval into intervals with an exponent strictly between 17/30 and 0.99, filling any remainder with the Brun–Titchmarsh upper bound); the proof only needs the stated mean-square conclusion. Brun–Titchmarsh gives (P(t)\ll_\theta H/\log X) everywhere in the integration range. Thus
```
∫_{X−H}^{2X} |P(t)−H/log X|² dt = o(XH²/log²X).
```
This density-one theorem by itself cannot be applied at the twin starts: all the twins might be in its exceptional set. The sliding identity and a twin second-moment bound are what make it transferable.

## Sieve control of the alignment

Expanding the square of (T), the diagonal costs (H A_X\ll XH/\log²X). A pair of distinct starts at difference h contributes at most H, and only h≤H contributes. The [uniform Selberg upper bound](https://www.cambridge.org/core/journals/forum-of-mathematics-sigma/article/on-the-hardylittlewoodchowla-conjecture-on-average/C19085D31D180641DCE8C6208B5061DA) gives (O(S(h)X/\log^4X+1)) pairs at a permitted h. Inadmissible h and the overlapping case h=2 contribute at most O(1) per h. The [parallel-pair singular-series mean](https://github.com/eliottcassidy2000/math/blob/18b975f1572787ac7538ddfabfc41dc9b765d951/research/hardy-littlewood-triangle-deficit-from-almost-all-parallel-quadruples.md) gives (sum_{1\le h\le H}S(h)=O(H)). Hence
```
∫ T(t)² dt ≪ XH/log²X + XH²/log⁴X + H² ≪ XH²/log⁴X.
```
Cauchy–Schwarz now bounds the error in replacing P by H/log X in the identity by (o(XH²/\log³X)). Divide by H to obtain the asserted unconditional comparison. The short-interval prime input only concerns ordinary primes, and the sieve supplies an upper bound, not a twin main term.

The near-diagonal four-prime test can use a smaller band; the tent test trades band width for a lower number of primes and unconditional calibration of one factor. Dyadic twin increments (A_X\sim 2C_2 X/\log²X) telescope to the cumulative twin main term by geometric summation; the finitely smaller scales are negligible by the twin sieve bound.
