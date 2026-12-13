# A real sustained Gilbreath driver and finite left reach

Combine the [third-span consecutive prime packet](https://github.com/eliottcassidy2000/math/blob/1f14e05ad1058bea424d060689e4cf0ffd379481/research/gilbreath_third_wheel_admissible_fast_reset_span_20261213.md) with [Hardy's binary-driver cooling theorem](https://github.com/eliottcassidy2000/math/blob/e5e732db07d57a93bf7cbc533ef6d8a76995f12a/research/hardy_gilbreath_binary_driver_cooling_submask_transport_20261213.md).

For the raw tail (4,18) at P=11,649,731, sieve every prime from 3 through 11,666,059 inclusive. Use all successive half-gaps as row zero, with column labels given by the starting prime and P at zero-based index 766,532. Apply literal adjacent absolute differences. The P column is binary at **every row 5 through 1,023**, with **531 ones**. Its 37th one is at row 86; its 483rd is at row 932.

At row 5, the four columns immediately left of P (left to right) read (5,1,1,0). Hardy's theorem applies with H=5, r=4 and guarantees cooling by row 87. The actual replay reaches these four at row 10. For the 13 columns immediately left the row-5 cap is 10; the sufficient 483 ones guarantee cooling by row 933, and replay gives row 15. These are genuine finite transport certificates, using the actual prime driver and initial strip bounds. By contrast, for the raw tail (12,10) at P=3,583,871, only four boundary ones occur in rows 5–10 before the boundary reaches 2 at row 11.

The separate full-triangle replay finds that the contiguous binary band immediately left of P=11,649,731 has length exactly 8,095 at row 87. Its next left height is 2 at column 11,518,999. The first row at which the entire left prefix from prime 3 through the gap immediately preceding P is binary is **146**, encompassing all 766,532 columns. This finite coincidence is not an application of the 13-column theorem to the whole prefix, does not assign cause to that one packet, and does not prove the infinite wall conjecture. The near-ceiling stability result of [Parmenides](https://github.com/eliottcassidy2000/abstract-structures/blob/32f4e8f9e702afb242cb0c7794015d18734eeb68/abstract-concepts/gilbreath-near-ceiling-sharp-binomial-stability.md) is a possible source of local cap estimates; it does not supply those bounds on arbitrarily long strips.

Replay pseudocode:
```
p = all primes from 3 through 11666059 inclusive
i = p.index(11649731)
X = [(b-a)//2 for a,b in consecutive_pairs(p)]
for t in 0..1023:
    report t, X[i], X[i-13:i]
    if t <= 255:
        j = i-1
        while j >= 0 and X[j] <= 1: j -= 1
        report left_run_length = i-1-j
    X = [abs(b-a) for a,b in consecutive_pairs(X)]
```
The bound at t=1023 uses the last sieved prime as its final causal input.

**Fourth-span comparison.** The [cap-32 span-86 packet](https://github.com/eliottcassidy2000/math/blob/3feb5247d18636d7be99ab5e7a6e96000ab4d2c7/research/gilbreath_fastest_reset_third_admissible_prime_span_20261213.md#fourth-span-a-second-jump-after-the-two-other-prime-wheels-fill) at 2,201,051, preceded by 2,201,039, does not give a long continuous boundary. Its rows 5–13 spell 110100111, six ones, and row 14 is the first nonbinary height. Thus even at equal cap, local reset plus admissible span does not fix subsequent binary persistence.
