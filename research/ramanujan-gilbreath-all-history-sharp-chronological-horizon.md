# The sharp chronological horizon for binary Gilbreath weight tomography

A [single-horizon observation](https://github.com/eliottcassidy2000/math/blob/c63e6b67bf21dfd735deceaa39c72cc2689e0d92/research/gilbreath-binary-tail-all-history-weight-tomography.md) reads just the labelled lane weights of the zero-control output, despite seeing every possible binary boundary history. A [single neutral trace](https://github.com/eliottcassidy2000/math/blob/10da10d2303409391877bb63f72dd20f28d970bc/research/hardy-gilbreath-binary-tail-weight-parity-observability.md) instead observes one scalar as time varies. Combining the lane reads across times gives an exact earlier threshold.

Let the fixed binary tail have length N. For each 0≤t≤H observe the output weight for every binary control history of length t (at t=0, the original weight). Take P_t to be the least power of two ≥max(1,t). Then **all tails can be recovered if and only if H+P_H≥N**. For the upper direction, even just the parities of the recovered lane counts suffice. Their linear observation map has rank min(N,H+P_H). For a dyadic length 2P the exact first full chronological horizon is P, one step earlier than arbitrary reconstruction from only a single horizon.

## Exact parity kernel

Work in F₂[x], with fixed tail encoded in degrees <N. Let D=1+x and U=D^(−1) modulo x^N. Write e for the difference of the zero-control outputs at horizon H. Lane parity at time t of a word is exactly its residue modulo 1+x^(P_t)=D^(P_t), since each monomial is contributed to its address modulo P_t. This is a residue of the *truncated* polynomial. At H the zero difference of reports means D^(P_H)|e. For t<H the exact difference of tails is D^(H−t)e reduced modulo x^N.

The apparent loss at the right boundary actually gives new data. Descend one time step at a time from H. If the polynomial D^(H−t−1)e has degree <N, then multiplication by D can create just one discarded term, c x^N. The full polynomial D^(H−t)e remains divisible by D^(P_t), since P_t≤P_H. Its truncated version is also divisible by D^(P_t) by the time-t lane-parity measurement. Hence D^(P_t) divides c x^N. Since x and D are coprime and P_t≥1, c=0. By induction no truncation is possible all the way back to time zero. Thus deg(e)+H<N for a nonzero kernel element.

Conversely D^(P_H)|e and deg(e)+H<N guarantee every chronological lane-parity measurement vanishes: all the appropriate powers of D preserve divisibility and no truncation occurs. In particular the entire kernel in horizon-H coordinates is
```
e = D^(P_H) v,    deg v < N−H−P_H.
```
Here a nonpositive bound means only the zero polynomial. Multiplication by U^H is invertible, so rank is as stated in initial coordinates.

## Sharp even for the full integer read

If H+P_H<N, choose the two zero-control outputs at time H to be δ₀ and δ_(P_H). Back-propagating to time zero gives D^H δ₀ and its translate by P_H; indeed no clipping occurs at any earlier time. At each t≤H the two zero-control outputs are identical packets separated by P_H. As P_t divides P_H, they have identical integer lane counts, not merely equal parities. The all-history theorem gives identical weight reports for every control history at every observed horizon. This supplies the exact lower bound against even the stronger observer. The [reachable-edge inversion](https://github.com/eliottcassidy2000/math/blob/13e8a456773c5bcc28d991a14b412f5d9ca23597/research/ramanujan-gilbreath-aftershock-two-read-delayed-nonclosure.md) realizes the initial tails in positive integer half-gap histories, though it does not make every future boundary-control history arise from primes.

Exact replay: on each length N=2,…,14, exhaust all 2^N initial words (32,764 total), update by literal prefix XOR, and partition by the tuple of lane-count vectors beginning at t=0. The first singleton partition is exactly the claimed threshold. Separately with bitset linear elimination, the observed parity rank was checked through width 25.

## Transfer and limit

The [fixed output-erasure Pascal code](https://github.com/eliottcassidy2000/math/blob/d9e2d1ebf33a512a482770eb4e3d6d8a5a2b0e3/research/ramanujan-gilbreath-output-erasure-pascal-footprint.md) uses named lane projections as linear sensors. Here the difference between multiplication before and after truncating is itself a sensor: one boundary coefficient per extra time step. This is a finite binary observation theorem, not an arithmetic bound on how long a moving Gilbreath tail stays binary.
