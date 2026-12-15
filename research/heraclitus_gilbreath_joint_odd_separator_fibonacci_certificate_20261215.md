# Exact joint Pascal and separator certificate for a cap-six Gilbreath wall

**PROVED for a supplied capped row; FINITE-EXACT prime fixtures.** Starting at a checked leading 1, write the off-wall row as 2x, with x_i in {0,1,2,3}. A reader may query either one anchored Pascal parity q_t or one separator flag s_i = [x_i in {1,2}], at unit cost. No parity stream is supplied. The goal is a positive certificate for this particular safe row against every capped completion consistent with the replies. The result does not measure unrestricted linear sketches, integer aggregates, optimal raw prime reads, the cost of finding the witnesses, or early cap certification.

The [supplied-parity interval rule](https://github.com/eliottcassidy2000/math/blob/e3fce0e0086208ee01ec8be91124023dd85bc9b6/research/ramanujan_gilbreath_cap_six_minimal_interval_wall_certificate_20261215.md) used short high-bit lists after paying for an entire parity stream. The concurrent [unsupplied-parity fixed-separator chain](https://github.com/eliottcassidy2000/math/blob/40c45224528d612fd84838fa62ba854e3ec3af60/research/nemenyi_gilbreath_sparse_pascal_audit_without_supplied_parity.md) trades that stream for 2,004 reads on the million-prime cap-six fixture. Grow the separator addresses *with* the odd times instead: the exact price in the two-coordinate observer above is **31** at the same handoff.

## Remove all unconfirmed positive bits

The map x -> (q,s) is a bijection on two binary tapes. Pascal subset inversion gives the raw parity p from q, independently of the separator flags. Then each pair (p_i,s_i) names a unique height. In particular no unknown flag is constrained by a parity reply or vice versa.

Let w be the first odd Pascal time on the actual safe row. Necessarily x_i=0 for i<w, by the all-even block rule, and x_w=1: its raw parity is odd and absence of a separator in [0,w] would fail. Both negative marks at each i<w must be read. Changing just q_i to 1 gives raw height 3 there if s_i=0, while changing just s_i to 1 gives height 2 there if q_i=0. Keep all other observed coordinates. Each makes an unsafe completion. If no odd time exists, this accounts for all 2n reads. Otherwise q_w must be read too: leaving it free allows all q through w to vanish, so s_w=1 at even parity gives height 2. Likewise s_w must be read, since leaving it free allows a wholly cold first odd hull. There is no compensation from reports after w.

After w, the easiest way to defeat a partial transcript is to turn off all unread q and s bits. For a depth t, the interval rule uses [t-j,t], where j is the last odd Pascal time at or before t; it is weakest when j is as large as possible. Adding any unconfirmed odd time can only enlarge this interval; adding separator flags can only help. Thus the all-off completion is simultaneously the worst at every later depth. It is realizable by the bijection. Consequently negative late reads cannot help and a pair of positive marks (j,k) protects precisely the appropriate time interval, **max(j,k) <= t <= j+k**. The exact criterion is coverage of [w,n-1] by the union over all marked odd times j and separator sites k. This tests safety, not reconstruction.

## Shortest path and sharp Fibonacci floor

Start with (j,k)=(w,w). If their joint coverage has reached j+k, the next increasing mark of either type must be no later than j+k+1; otherwise the next depth fails. Updates only increase that component and retain the other. Positive marks can be ordered by time for necessity: at any depth the largest eligible mark of each type gives the farthest covered endpoint. For sufficiency, every update's new interval starts no later than the current endpoint plus one; even an out-of-order update cannot open a gap.

For a chosen type, jump to the latest available mark no later than j+k+1. Anything smaller is dominated componentwise; the larger state can simulate every future choice or already contain its effect. Breadth-first expansion of these two jumps, dropping dominated states at each level, gives the exact least number of late positive reads. It records both coordinates, not just the current sum: equal sums can admit different next jumps.

Put A=j+1, B=k+1. One update can replace one coordinate by at most A+B. After r updates the greatest possible sum is F_(r+3)(w+1), attained by alternating updates to the smaller coordinate, with F_1=F_2=1. For the upper bound, sort each pair; replacing the smaller coordinate by the sum dominates replacing the larger, and iteration gives the Fibonacci pair. The best-case bound is sharp: prescribe both binary tapes to be ones after index w, zero before, and invert Pascal. This is a safe capped fixture with all the necessary marks available. Therefore m positive reads (including the first pair) require F_(m+1)(w+1) >= n+1, plus the 2w forced initial reads.

## Real prime rows

Counts N include the prime 2. The replay generates consecutive primes by sieve and checks the exact early leading entry until the first handoff. The later certificate deliberately permits all cap-six completions even if the actual row has a smaller cap.

| N | First cap 8 | First cap 6 | Initial 2w | Exact two-type reads | Fibonacci floor incl. initial |
|---:|---:|---:|---:|---:|---:|
| 100 | 4 | 9 | 12 | 18 | 18 |
| 1,000 | 23 | 27 | 2 | 17 | 16 |
| 10,000 | 54 | 56 | 0 | 21 | 20 |
| 100,000 | 86 | 92 | 2 | 27 | 26 |
| 1,000,000 | 139 | 141 | 0 | 31 | 30 |
| 2,000,000 | 159 | 161 | 10 | 38 | 38 |
| 4,000,000 | 159 | 161 | 10 | 39 | 39 |

The four-million schedule uses 29 positive marks, and ends with odd times 1,112,626 and 2,912,895 and separator sites 687,641 and 1,800,268. In contrast, [the known cap-four promise gives six binary XOR reads there](https://github.com/eliottcassidy2000/math/blob/f9945c94bdaff8860f13698086a95b7fa089c439/research/gilbreath_four_million_cap_four_handoff_and_sharp_five_reads_20261215.md). That stronger cap excludes some of our adversarial completions. The selected positive q marks are allowed as direct XOR queries here; reproducing just those marks from independent raw off-wall parity coordinate reads requires the union of their submask supports. On the chosen million-prime schedule that is 10,035 leaves. This is not an optimized raw-leaf certificate.

[Node replay](https://github.com/eliottcassidy2000/math/blob/9116f28d3b7bb23d269ab79fabc34340a0d1a45f/04-computation/heraclitus_gilbreath_joint_odd_separator_certificate_20261215.js) contrasts exact difference walls against all report subsets for every safe cap-six tape through length five (304 positive instances), independently verifies chosen marked coverage, and prints the fixtures. The reusable mechanism is alternating clocks: making the newest separator travel with the newest certified odd time, rather than asking one fixed mark to follow a vastly longer tape. The remaining arithmetic issue is proving a capped anchored entry and enough usable marks without assuming either.
