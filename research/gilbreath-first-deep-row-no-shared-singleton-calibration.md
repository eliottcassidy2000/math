# A first-deep-row packet code without shared singleton reads

At the three-quarter blind reference, trust the shallow reports as in the [first deep row block theorem](https://github.com/eliottcassidy2000/math/blob/ed149cf2217dc6c0251c44abce622c304d50e057/research/fermat-gilbreath-first-deep-row-exact-block-fault-distance.md). The first deep row suffices to correct one bad **raw later-gate packet** at P≥32 without reading the reference or any of the three shared earlier singleton configurations. The full active/inactive menu gives distance P/8−1 in the calibration model below.

## Remove the singleton through inactive packets

Keep the three earlier gates g_i of the linked proof; they form a tree on the four unresolved shallow pieces. A later gate h returns the raw packet (F(h),F(g_1,h),F(g_2,h),F(g_3,h)) modulo 16, using each configuration once. Subtract its own first entry from each of the other three. Then the derived packet is
```
V_h = A              if h is inactive,
V_h = A + 8·e        if h is active,
A_i = F(g_i)−F(empty).
```
Here e is the triple of unknown bridge bits. The formula is just the mixed difference identity. It uses no shared raw singleton or baseline. An arbitrary fault within one raw packet affects at most one derived packet.

At w=P/2+1 the invisible columns are all odd. The active columns are exactly 1 mod 4, and their bridges to the three g_i are odd. There are P/8 active columns and P/8−1 inactive columns (3 mod 4). An inactive later gate has zero mixed term on each of the three earlier gates irrespective of its bridge, so its packet really calibrates A. All the raw configurations here are distinct because the later columns differ and the earlier gates have smaller depth.

For 2e_err+s_erase<P/8−1, correct the two repetition words separately and subtract their decoded values. This reconstructs the three bridge bits and hence the full source quotient using the trusted shallow report. In particular at width 32, three active and three inactive packets suffice for one arbitrary packet fault; the fourth active packet is unnecessary. At width 16 this method has only one inactive packet and does not certify one-error correction. Allowing a fault in an earlier raw singleton has no effect, since these deep reads never use that singleton.

## Exactness of the calibration code

In the abstract derived-packet model with arbitrary common A in (Z/16)^3, two distinct bridge triples cannot agree on both packet classes. The distance is therefore min(number of active, number of inactive). Equality follows by choosing the nuisance difference to cancel 8·(e−e') on the larger class. For this calibrate-by-differences code, three packets of each type are necessary for a uniform one-fault guarantee. This lower bound is not asserted for every raw decoding strategy exploiting further arithmetic restrictions on A or the trusted shallow data.

This distinguishes independent paired bits, raw gate packets, and individual raw-symbol faults. It is a frozen transport experiment, not a perturbation theorem for actual primes.
