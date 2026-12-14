# Sliding resets on actual prime signs, and the exact two-copy obstruction

The [transported-interval reset test](https://github.com/eliottcassidy2000/abstract-structures/blob/682e47efef2debbb9693ec37add393eb6b381d9d/cards/marked-ray-escape/gilbreath-copy-exact-reset-interval.md) detects erasure of an incoming message for the two-state joint parity-edit optimizer. Here the transport is made independent of the starting window. This gives a linear-time exact sliding certificate and a sharper arithmetic statement for two copies. No optimizer reset below asserts an integer Gilbreath reset.

## 1. One global transport for all sliding windows

Use the global transported intervals \(I_i=[\alpha_i-c_i,\alpha_i+c_i]\) from the cited test, computed without restarting the gauge. For a suffix starting at step \(h+1\), its transport begun from the identity differs from the global transport by a *fixed isometry* on every subsequent coordinate. Indeed the affine maps stripped of clipping are composed in chronological order: the global composition through \(i\) equals the local composition through \(i\) after the global composition through \(h\). Conjugating by the latter once gives the suffix transport, so its intervals are all translated or reflected together. Their intersection has the same width. A window has not reset iff its largest lower endpoint is strictly smaller than its smallest upper endpoint. Thus two monotone deques give the longest sliding nonreset window, not just the longest member of a greedy partition. Advance the right edge by one, evict from the left until the inequality is strict, and record the length. Each interval enters and leaves each deque once.

On the first \(2^{20}\) actual prime signs at unit prices, the exact longest sliding nonreset lengths (number of update edges) are:

| Copies | Twist 0 | Twist 1 |
|---:|---:|---:|
| 2 | 18 | 19 |
| 4 | 14 | 16 |
| 8 | 17 | 18 |
| 16 | 19 | 14 |

Every contained window of 20 updates therefore resets, for all eight measured chains. This strengthens a statement about greedy packets to an arbitrary starting point on that one finite tape. It is not an extrapolation to longer prime tapes.

## 2. With two copies only an exactly opposite run can delay reset

Let \(\sigma_i,\tau_i\) be the two observed signs, with the correction twist undone. Write \(r_i=\sigma_i\tau_i\), and gauge the message by \(\sigma_i\). The gauged field is \(a(1+r_i)\), and the gauged coupling is \(b(1+r_i r_{i+1})\). A change of \(r\) gives a zero edge and resets immediately. An opposite-sign run \(r_i=-1\) has zero field, coupling \(2b\), and never resets internally for \(b>0\). In an agreeing run \(r_i=+1\) every update is \(d\mapsto 2a+\operatorname{clip}(d,-2b,2b)\). After \(k\ge1\) steps its surviving width is \(\max(0,4b-2a(k-1))\). For \(a,b>0\) its first internal reset is at \(k=1+\lceil2b/a\rceil\). Thus, writing \(L_\pm\) for the longest constant runs of \(r=\pm1\) in columns, and treating an absent run as length zero, the longest sliding nonreset length is
\[
 \max\big(0,\ L_--1,\ \min(L_+-1,\lceil2b/a\rceil)\big).
\]
The two-copy prime scan has \((L_+,L_-)=(20,19)\) for twist zero and \((19,20)\) for twist one, so the longest deserts really are the opposite-sign runs.

For actual shifted prime-sign rows at distance \(P\), a change of \(r\) is exactly a mismatch of the consecutive half-gap parities at shift \(P\), independently of the twist. Thus the [unconditional mismatch in every fixed power band](https://github.com/eliottcassidy2000/math/commit/04a6155d578700636ddfa31c9a8b3b4f024cadb7) gives a literal two-copy zero-coupling reset in every such band \([N^u,N^v]\) for \(P\le N^{v-\delta}\) and large \(N\). This applies only on bands covered by the input and does not force a reset in a short terminal band at a comparable shift.

## 3. Fair two-copy extreme law

For fixed positive prices on iid fair columns, \(r\) itself is iid fair. The agreeing bound is fixed while the longest opposite run grows, so the reset desert has the same law as one less than the longest opposite run up to probability tending to zero. More explicitly let \(B2^{-\ell}\to\lambda\in(0,\infty)\) along integers \(\ell\) and column counts \(B\to\infty\). Then
\[
\Pr(\text{longest nonreset window}<\ell-1)\ \longrightarrow\ e^{-\lambda/2}.
\]
To see this, count marked starts consisting of a \(+\) followed by \(\ell\) minuses. Away from the initial boundary a run of length at least \(\ell\) has exactly one such start. The boundary event has probability \(2^{-\ell}\). Different starts at overlapping distances \(1,\ldots,\ell\) are incompatible; otherwise the tests are independent. For each fixed factorial moment, the number of separated ordered tuples is \(B^k(1+o(1))\) and each contributes \(2^{-k(\ell+1)}\). Hence the count tends to Poisson of mean \(\lambda/2\). In particular the typical desert scale is \(\log_2 B\), with lattice-scale fluctuations, not a fixed universal packet length even on fair signs.

## Linear replay

Use the same sieve through 17,000,000 as in the linked interval test. For each copy count \(m\) and twist compute fields \(f_i=\sum_r(1-2(c_{rB+i}\oplus(r\bmod2)\tau))\) and edge sums \(J_i=\sum_r(1-2(c_{rB+i}\oplus c_{rB+i-1}))\) at \(i=1,\ldots,B-1\) in order. Maintain global \((A,S)\) initialized \((0,1)\): insert \([-SA-|J_i|,-SA+|J_i|]\) then update \(A=f_i+\mathrm{sgn}(J_i)A,\ S=\mathrm{sgn}(J_i)S\), taking sign \(+1\) at zero. The max-lower and min-upper deques with left eviction give these first witnesses in order (inclusive, one-based update index):
\[
 (362332,362349),\ (162689,162707),\ (215801,215814),\ (215801,215816),
\]
\[
 (114448,114464),\ (76314,76331),\ (44543,44561),\ (56806,56819).
\]
The arithmetic comparison is exact with integer endpoints. For a general weighted input each update remains one ordered interval.

## Archive transfers

- [Orange staircase ports and odd wedge](gilbreath-staircase-colours-odd-wedge-and-borrow.md): the ordered port and its arithmetic state are distinct; a frame change must transport both rather than recolor the mark.
- [Collatz retained descent credit](../05-knowledge/results/collatz_credit_zeta_bridge_20261005.md): retain the affordable state interval until an exact crossing, rather than stop at an apparent local improvement.
- [24/25 archive of marked scales](../05-knowledge/results/rh_24_25_archive_context_map_20261209.md): a maximum over arbitrary shifts is stronger than a selection of aligned cuts, even if both are computed from the same data.
