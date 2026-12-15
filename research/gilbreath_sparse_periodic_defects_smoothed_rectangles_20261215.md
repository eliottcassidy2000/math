# Triangular windows bound Gilbreath packets with clustered or scattered sign defects

Retain the [mixed periodic model](https://github.com/eliottcassidy2000/math/blob/4c889a1de899747e2604ef4f47b2bc7234a10dcd): q odd prime, normalized prime residues nonzero, Δ²r_i=σ_i with a mixed q-periodic word, and hence the original absolute first half-gap differences have fixed nonzero residue modulo q. Let b be the number of minority signs in the period. The following are upper bounds on input primes:

1. If the longest constant-sign run has length L, put m=min(q,L+2). Then the packet size is less than
```
                   q(2(q−m)+4sqrt(q)+2).
```
In particular **one minority sign per period costs at most 4q^(3/2)+2q**. The logarithm in the sharp-cutoff Kloosterman estimate is not needed for an empty block interval.
2. The minority signs need not cluster. With arbitrary placement, the packet size is less than
```
             q(5b+2) + sqrt(12(b+1)) q^(7/4).
```
This is subquadratic when b=o(sqrt(q)). In particular fixed b gives O(q^(7/4)) rather than a bound of order q². The clustered bound is stronger when q−m is small.

These are deterministic conditional bounds on primes, not a proof that their signs have either property.

## Triangular weights: one rule for both bounds

For an interval I of length l in F_q choose its contained interval of length 2M−1, M=floor((l+1)/2). On that smaller interval use the translated autocorrelation of the indicator of [0,M−1] (weights 1,2,…,M,…,2,1). Write W for this nonnegative weight. Then
```
               Σ W = M²,   max W=M,   Σ |Ŵ|=qM .
```
For the last identity, before translation the transform is the absolute square of the short indicator's transform. Parseval gives the exact L1 norm. All transforms here are unnormalized forward sums. This is the change from a sharp interval to weighted emptiness, which removes the logarithm.

As before, r_(j+kq)=D_j+A_j k with A_j=C(j−j_*), C≠0, and the exceptional phase j_* set aside. At every other phase j there is exactly one K_j modulo q with r_(j+qK_j)=0. Let t be the first zero index from the given start and J=floor(t/q) the number of completely zero-free initial blocks. These blocks make the rectangle [any phase interval] × [0,J−1] empty of the marked zero graph.

## One phase arc: complete the square, smooth the block window

Rotate to the start of a sign run of length L, discarding at most q−1 input terms (if the packet is shorter, the bound already holds). On m first phases D_j is quadratic, so at w=j−j_* the zero condition is
```
               (σ/2)w²+(β+Ck)w+γ=0,    w≠0.
```
If γ=0, each block has one nonexceptional root over the full field except possibly one block. All such roots in the J clean blocks must lie outside the chosen m phases. Each outside phase occurs at most once, so J≤q−m+1.

If γ≠0, the number of roots over the full field is F(k)=1+χ((β+Ck)²−2σγ), and none is the exceptional w=0. The nonconstant character factor has every Fourier coefficient bounded by 2sqrt(q), including its mean coefficient −1, by the [square-completion calculation in the first proof](https://github.com/eliottcassidy2000/math/blob/4c889a1de899747e2604ef4f47b2bc7234a10dcd) and [Weil](https://pmc.ncbi.nlm.nih.gov/articles/PMC1079093/). Weight the clean block interval by W with M=floor((J+1)/2). Then Σ W F≥M²−2sqrt(q)M. On the other hand every root lies outside the chosen arc, so Σ W F≤(q−m)M. Thus M≤q−m+2sqrt(q) and J≤2M. Since t<q(J+1), restoring the discarded terms proves the first bound. J=0 is immediate.

## Scattered defects: smooth both coordinates and keep the degenerate runs

Negate signs and residues if needed so −1 is the minority. Then C=−2b modulo q. Split the q linear phase positions into at most b+1 majority runs and b minority positions. A majority run starts at i; let c_i be the count of minority signs strictly before i. On that run D_j is a quadratic with leading coefficient 1/2 and linear term v−1/2−2c_i. To see it, the base all-plus sequence has D_j=x+jv+j(j−1)/2; each earlier minority at d contributes −2(j−1−d). At the run's first j the possible preceding d=j−1 contributes zero, so the same fixed preceding set is valid on the entire run.

After the common translation w=j−j_*, the coefficient of w is β_i=β_0−2c_i, β_0=v−1/2+j_*. Denote the constant coefficient of this run's polynomial by γ_i.

**Nondegenerate run γ_i≠0.** Its extended marked zero graph has the parametrization
```
                  k=f(w)=−(w/2+β_i+γ_i/w)/C,  w≠0.
```
Each nonzero bivariate Fourier frequency (u,v) has complete graph coefficient Σ_(w≠0)e_q(uw+v f(w)). If v=0 it is −1; otherwise it is a Kloosterman sum up to a unit phase, with reciprocal coefficient nonzero (if its linear coefficient vanishes the sum is −1 up to phase). Thus all nonzero coefficients have absolute value ≤2sqrt(q). The zero coefficient is q−1. Put triangular weights inside this run (length l) and the J clean blocks. Their product has zero mass on the graph. Expanding in both Fourier variables yields
```
  (q−1) M² N²/q² ≤ 2sqrt(q) M N,
  where M=floor((l+1)/2), N=floor((J+1)/2).
```
Thus lJ≤8q^(5/2)/(q−1)≤12q^(3/2), using q≥3. For J≥1 the total nondegenerate run length l_nd is at most 12(b+1)q^(3/2)/J.

**Degenerate run γ_i=0.** The nonexceptional phases obey
```
                    −2C K_j−2β_0 = j−j_*−4c_i .
```
To see how many block labels these runs must cover, extend the integer map F(j)=j−4c_j to *all* phases using c_j equal to the number of minority signs strictly before j. It starts at zero, moves by +1 or −3, and ends at ≥q−1−4b. Its image modulo q contains at least q−4b distinct values: upward motion cannot skip integers. Delete the b minority positions, the l_nd nondegenerate positions and the one exceptional phase, and translate by −j_*; at most that many image values are lost. The surviving values are marked block labels after the invertible affine relabeling on the left. The J clean labels are disjoint from them, so
```
                 J ≤ 5b+1 + l_nd .
```
Consequently J≤5b+1+sqrt(12(b+1))q^(3/4). Multiplying by q and using t<q(J+1) proves the second bound. This argument is why simply requiring every long run to be nondegenerate is too restrictive: the exceptional linear runs can instead cover the block labels themselves.

## Replay connection

The [zero-pair involution and bucket replay](https://github.com/eliottcassidy2000/math/commit/026f46f8c38a79e14340d3296ab8a417903df797) improves the previous one-defect exact algorithm to O(q²) time. The bucket pairing counts precisely which phases share a block, but zero-free windows still need the residue addresses. The analytic argument here asks whether an entire weighted rectangle avoids all marked zeros. It does not identify how long an extremal clean window actually is, or whether an admissible residue extremizer is attained by consecutive primes.
