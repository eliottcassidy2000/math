# Completing the hard (7,31,127) trace-clock family and two further re-entry families

[Weil's interpolation](./weil-gilbreath-infinite-four-factor-reentry-3-7-31.md) gives the hard base (7,31,127) for compatible fourth exponents d>=17. The remaining six exponents are covered here. Thus for **every** d>1 coprime to 105, with q=2^d-1 and P=27559q, the first width after P at which the whole odd clock is admissible again is exactly 2P-1. The primitive polynomials and phases are arbitrary. The simpler base tests also prove two further all-compatible families, (3,7,127,q) and (3,31,127,q).

## Moment convention

For a three-factor period Q put M(L)=sum of squared length-L signed windows. With q the fourth period and L=qa+b, define
```
E(L)=(q+1)[(q-b)M(a)+b M(a+1)]-M(L)-L(P-L+1).
```
This is the excess used by [Euclid](./euclid-gilbreath-all-two-factor-clocks-first-width-reentry.md) and [Neményi](./nemenyi-gilbreath-four-factor-trace-clock-reentry-moment-repair.md); E(L)=E(P-L). Nonnegative excess excludes an intermediate passing width (at equality, the all--L or 1 window sums could not transition by steps of at most two). The full period and width 2P-1 pass by signed total +1; width P+1 fails because there is a negative sign.

For Q=27559, put V(t)=M(t)-t^2/Q. The exact divisor table gives
```
min_(2<=L<=Q+1) [L(L+Q-1)-M(L)] = -82824
min_(1<=a<=ceil(Q/2)) [Q M(a)+(Q-1)a^2-Q^2 a] = Q-1
max_t Q V(t) = 6109523033152.
```
Also M(a)>=a on the interpolated range, and the first line's expression is at least 4 for 2<=L<=31. The first line applies over all L>=2 by reducing to one residue class and using growth of the quadratic. As in Weil, for L>=q the interpolation and the inequality b(q-b)<=q^2/4 give E(L)>=-max V: the coefficient of q^2 is at least 3(1-1/Q)/4 and the coefficient of q is nonnegative.

## Closing d=11,13,16 without large scans

Set D=d+15. A length-(D+1) run of negative signs is impossible by the binary recurrence (the recurrence polynomial is nonzero at 1). It increases the moment obstruction by
```
2 floor(L/(D+1)) (P-L).
```
Both the half-window L and its complement must be tested; when both are at least D+1, this correction in either orientation is at least L(P-L)/(D+1).

Take L=min(L,P-L) for the excess E. If 2<=L<=D, the original moment test passes as an obstruction, since D<=31 and L<q. If D+1<=L<q, the improvement is at least P-D-1, larger than 82,824, covering the short-window lower bound. If q<=L<=P/2, the improvement is at least q(P-q)/(D+1). Already at q=2047,d=11 this is greater than 4 billion, whereas max V is less than 222 million; the margin grows since q^2/(d+16) is increasing. This exhausts the three missing larger exponents.

For d=2,4,8, a direct residue-moment scan of both orientations gives:
```
q     min E    min corrected E, first half    min corrected E, second half
3          0                           4                         18376
15    -61996                           4                         82680
255 -1061484                          4                       1171260
```
For these scans use L=2,...,floor(P/2); record E plus each orientation's own correction. The table uses only autocorrelations, not particular primitive choices. Together with Weil's d>=17 result this closes the stated family.

## Two more bases, all compatible exponents

Here the raw moment already suffices. The following table lists Q, the minimum nonnegative short-window excess on 2,...,Q+1, the minimum integer interpolation margin on 1,...,ceil(Q/2), the maximum QV and a sufficient q threshold:
```
base           Q     short min     int. margin       max QV       q threshold
3,7,127        2667       0           2666         6639062160          1823
3,31,127      11811       0          11810       523594169472          7689
```
For each, M(a)>=a on the interpolation range. The large-factor proof is the same positive margin argument as in Weil's first family. The only smaller compatible q for the first base is 31, which has raw minimum E=0 at 20 and 21. For the second base the smaller compatible q are 7, 511 and 2047: q=7 gives the same 20 and 21, while the two others have minimum zero at 92 and 93. These are exact scans with the same divisor formula.

## Reproduction and scope

For any of these fixed three-factor lists, form eight pairs (g,w): g is the product of a subset of the periods and w is the product of (p+1) over the subset, with sign (-1) to the number of omitted periods. For L=gu+v (0<=v<g),
```
M(L)=sum_(g,w) w*(g*u*u+(2*u+1)*v).
```
The small tables above can be independently verified from this formula; integers through these finite checks fit exactly in binary floating integer arithmetic, or use arbitrary precision. For efficient scans evaluate M(L) as (L^2+Q V(L mod Q))/Q from the Q-entry table, and use the short formula for M(a), M(a+1).

Archive connections: the [CRT phase clock](../01-canon/theorems/THM-3364-cyclotomic-boolean-clocks-berggren-t4-xor-and-crt-phase.md) identifies the independently addressable factors, the [sparse cyclotomic mask](../05-knowledge/results/slack_seminar_sparse_cyclotomic_mask_brownian_clock_20261210.md) retains a deterministic boundary recurrence, and the [trace tap law](./lagrange-gilbreath-trace-clock-tap-law-and-width-reentry.md) distinguishes a passing phase from simultaneous admissibility of the entire clock. The run correction depends exactly on the difference between these last two. No claim is made for all four-factor tuples, all cycles, or consecutive-prime realization.
