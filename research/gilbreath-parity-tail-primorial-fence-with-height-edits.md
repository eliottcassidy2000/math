# The primorial fence after finitely many unsigned height edits

**PROVED for prime residue admissibility; also a necessary condition for an actual tail above the stated primes.** The [unedited primorial fence](https://github.com/eliottcassidy2000/math/blob/9f0f4d87edd39b9630d27fbea21f72181a112d46/research/gilbreath-pascal-plateau-inverse-prime-gap-primorial-fence.md) uses a long arithmetic progression. The [two-level sharpness construction](https://github.com/eliottcassidy2000/math/blob/c26c7fd44f54121faba3860237de907c3bf81a8a/research/gilbreath-plateau-primorial-fence-sharp-admissibility.md) aligns two progressions. A parity-only tail can repair individual heights, so one needs the joint threshold for *all* remaining unedited pieces, not just a single modulus or the total parity.

Consider L consecutive positions for half-gaps. Fix e edited positions, 0≤e≤L: the other gaps equal a>0, and the edited values may be larger than a but have the same parity. Cut between the two prime positions across each edited gap. This produces e+1 consecutive arithmetic runs of prime positions of lengths ℓ_0,…,ℓ_e≥1, with sum L+1. Put m=max ℓ_i and let P(m) be the product of odd primes at most m (empty product 1).

**Exact threshold.** For that fixed placement, the possible reference values a for an admissible offset set are precisely the multiples of P(m). If the placement is also free, the least a is

    P(ceil((L+1)/(e+1))).

In particular a 64-gap tail with just one edit still needs a≥100,280,245,065 for admissibility, while three edits require a≥255,255. If the literal tail consists of actual primes all greater than m, the same divisibility is necessary, independent of whether the edits are upward or downward. The obstruction does not say that arbitrarily large edits are available in an actual gap array.

## Necessity

The longest intact run contains m prime positions in arithmetic progression with increment 2a. If an odd prime p≤m does not divide a, this single run fills all residues modulo p. Thus the tuple is inadmissible. If those positions literally hold primes greater than p, they also cannot fill the residues, since one would be a multiple of p but not p itself. Pigeonhole gives m≥ceil((L+1)/(e+1)), and balanced run lengths attain that minimum.

## Sharp simultaneous construction

Assume P(m) divides a. Write the edited half-gap between runs i and i+1 as a+b_i. Impose b_i even so the half-gap parity is unchanged. For every odd p≤m require b_i≡0 mod p. All half-offsets then coincide modulo p. For each odd m<p≤L+1 require instead

    b_i ≡ −ℓ_i a (mod p).

The next run's start differs from its predecessor's by ℓ_i a+b_i in half-offsets, so all starts coincide mod p. The union of the runs is contained in the residues of the longest progression, which has length m<p, whether or not p divides a. Distinct prime moduli and parity glue by CRT, and the b_i can all be made positive. Modulo 2 the full offsets are already constant, and primes p>L+1 cannot be filled by L+1 points. Thus the same reference a supports all wheel constraints together, not merely one wheel at a time. The CRT may make the upward edits very large.

As in the earlier sharpness construction, converting admissibility to prime occurrence needs a prime-tuples hypothesis (and separately excluding unwanted offsets). The statement covers the constant-parity **tail**, not synchronization with the preceding long gaps or the unsigned leading Gilbreath wall. It complements the [exact parity-only wheel span](https://github.com/eliottcassidy2000/math/blob/0a3e9e7eec8a1b904c4251fed874588008826d4e/research/gilbreath-parity-tail-exact-wheel-span-and-odd-run-recursion.md), which allows arbitrary height changes rather than specifying the number of edits.
