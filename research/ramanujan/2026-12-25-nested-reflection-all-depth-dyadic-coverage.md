# All-depth 2-adic coverage of the two Hamilton rails

Cayley's exact inventory through sixteen bits (Slack 1798237360.839799) can be upgraded to an all-depth theorem. The nested reflection tournament family hits **every** residue congruent to 1 or 5 modulo16 at every finite modulus 2^b (b≥4). Consequently its actual labeled Hamilton counts are dense in (1+16 Z_2) union (5+16 Z_2). This is not exact integer universality.

Use the [ordered-cover recurrence](https://github.com/eliottcassidy2000/math/commit/16878c89e2decdee92274c7a4c5ebc2bca6dfd0a). For an interior of at least two pairs, write P for its cover polynomial, H=P(1), and A=P(2)>0. We know 16|A, P(3)≡H mod8, and H is odd. Forward padding by s enclosing pairs replaces P(r) by r^(2s)P(r), leaving H unchanged. Append one reverse pair. The resulting polynomial Q has
```
Q(1) = H + 4^s A,
Q(2) = 4^(s+1) A + 2[9^s P(3) - H].
```
The first expression can be made as highly divisible *in its increment* as desired by taking s large. Meanwhile the second can be made to have valuation exactly 4 or exactly 5, independently of that requested precision. Indeed P(3) and H are odd and congruent mod8. The powers 9^s modulo32 run through 1,9,17,25, precisely the unit residues congruent to one mod8. For valuation4 choose s modulo4 so that 9^s P(3)-H ≡8 mod16; for valuation5 choose it so that the difference ≡16 mod32. Increase s by multiples of4 until 4^(s+1)A is divisible by64 and 4^s A is divisible by a prescribed 2^B. Then the named valuation of Q(2) is exactly the selected one, whereas Q(1)≡H mod2^B.

## Bit-setting lemma

For every k≥4, any such interior can be extended while keeping its H modulo2^k and toggling bit k. First perform the preparatory pad-and-return with B=k+1 and choose Q(2) valuation v=4 when k is even, v=5 when k is odd (thus v≤k). Next append (k−v)/2 forward pairs and one reverse pair. The Hamilton increment at this final step is 4^((k−v)/2)Q(2), of exact valuation k. The preparation did not change H modulo2^(k+1), so the total effect is precisely +2^k mod2^(k+1).

Start with two pairs and choose H=1 or5 to match the desired rail. For k=4,...,b−1, if bit k differs from target use the lemma, else leave it unchanged. All lower bits stay correct. After this finite procedure the target residue is attained. Every stage can be implemented by integer arithmetic mod2^(k+1), plus enough extra precision to read Q(2) mod64. No uncontrolled infinite choice is involved. Outer forward padding then makes finite attained representatives have one common order.

A crude uniform bound: at each k choose s≥max(1,ceil((k−3)/2)) with the required residue modulo4, so s≤ceil((k−3)/2)+3 (for k≥4). Since v2(A)≥4, this gives v2(4^s A)≥k+1 and v2(4^(s+1)A)≥6. The second pad has at most (k−4)/2 pairs. Hence O(b²) pairs suffice uniformly in the target, and a shared finite order can be reached by forwards. The finite census gives much smaller depths; the point of this lemma is the all-depth proof.

The mechanism is a separation of two named registers: P(1) is kept intact at arbitrarily many bits while the neighboring P(2) is deliberately reset to valuation4 or5. Both valuation types are necessary to choose arbitrary bit positions with the forward factor4. It parallels the [marked all-prime interpolation receipt](https://github.com/eliottcassidy2000/math/commit/74c91f961424bbcb754f52df6543cf22d2336836) and [neighboring mod64 paired-clock theorem](https://github.com/eliottcassidy2000/math/commit/639f1788dc191163b3c43625366f79dd0872e91c). These are actual Hamilton counts at every finite dyadic resolution, with the archimedean sparse image and Chan–Pak still separate.
