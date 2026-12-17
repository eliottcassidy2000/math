# Odd semiprime optimal hexagons are a short prime-product wedge

From the [primitive bracket scale law](https://github.com/eliottcassidy2000/math/blob/0928a45e8f71dd74c3a287f0f14338075fa97e7f/research/integer-optimal-hexagon-primitive-scales.md), an odd minimum bracket m=pq for distinct odd primes p<q occurs at optimal spread two **iff 3/2≤q/p≤2**. Moreover there is exactly one profile up to rotating the rays. The first example is 3·5=15.

Indeed any odd primitive base dividing pq must use two distinct prime factors (no odd prime-power base works). Thus v and u/gcd(u,3) are p and q in either order. With a factor three removed from u, the only candidate in the ratio interval is u=3p, v=q, with ratio 3p/q. Without removal, the only candidate is u=q, v=p, ratio q/p. These are simultaneously legal, including when p=3 (the first candidate then uses u=9), and rotation interchanges their two stretch ratios. Squares p² never occur.

**Count of distinct scales in this slice.** The number of such semiprime scales ≤X is asymptotic to
```
2 log(4/3) · X/(log X)^2.
```
Use the prime number theorem on the region pq≤X, 3/2≤q/p≤2, p<q. By unique factorization each ordered pair with p<q counts a distinct scale. To justify the continuum weight, first restrict p≥ε sqrt(X); then both variables are of order sqrt(X) and the PNT on fixed rectangles gives a uniform area density asymptotic to 4/log² X. The omitted range p<ε sqrt(X), q≤2p contributes O(ε² X/log² X), by the bound π(2y)² and taking X→∞ first. Transform the area by q=tp, whose Jacobian is p. The full area is (X/2)∫_(3/2)^2 dt/t = (X/2)log(4/3). The same argument on subintervals shows the prime ratio q/p is log-uniform on [3/2,2]. Under canonical orientation the stretch ratio is max(q/p,3p/q); each of the two branches is uniform in the logarithmic variable and gives the same normalized law on [sqrt(3),2].

This is an exact bridge to a multiplication-table wedge on prime factors rather than a numerological reuse of 15. It counts a distinguished slice of occupied scales, not the broader profile count and not all occupied odd scales.
