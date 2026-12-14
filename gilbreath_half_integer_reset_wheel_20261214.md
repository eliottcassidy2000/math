# Marked zero, half-integer subdivision, and the prime wheel for physical Gilbreath suffixes

This joins [Shannon’s marked-zero design](https://github.com/eliottcassidy2000/math/commit/eaa1d6cb5f0d3e0696648d0fbbe7d4b8e2570c97), [Hadamard’s backward capacity](https://github.com/eliottcassidy2000/math/commit/1b70d540953bf1093d83df9dc5941e3c9c5b13b1), and [physical common-suffix constraints](https://github.com/eliottcassidy2000/math/commit/1154a044652470360333d357828a7ad8c22a41b6). An entrance always means the normalized height progression starting at p=0 or 1; a lifted or shifted entrance cannot be silently substituted, as in [Euler’s gluing example](https://github.com/eliottcassidy2000/abstract-structures/commit/d17d881e590d8c3ee0dd42a644197d55fb30d7a1).

## Exact half-integer identity at a fixed word

For any fixed word of nonnegative integer drivers E, let R_0(E), R_1(E) count how many consecutive points on the normalized even and odd rails, respectively, the word sends *to zero* (possibly zero points). Let Q(2E) count how many consecutive points on the normalized odd rail the doubled driver word sends *to one*. Then

    Q(2E) = max(0, 2 R_0(E) − 1, 2 R_1(E)).

Proof. The composite real fold f for E has only integral breakpoints and slopes ±1 between consecutive integers. This follows inductively because the previous affine chart has integer intercept and slope ±1, so the preimage of the next integer driver adds no nonintegral breakpoint. Thus f(j+1/2) is the average of f(j),f(j+1). The doubled fold on the input 2j+1 gives exactly 2f(j+1/2). Consecutive averages of 1/2 hold precisely while these nonnegative integers alternate 0,1. Adjacent integer values always differ by one; in particular between two zero integer values two apart the middle value is 1. If the zeros start at 0 and there are R_0 of them on the even rail, the run of half-integers has length 2R_0−1; if the zeros start at 1 it has length 2R_1. Both phases cannot begin with zero, and if neither does, the first midpoint fails. This proves the identity without a search over entrance heights.

For a physical row, doubling the entire row doubles every driver. Positivity is unchanged. For an odd prime q, multiplying the prime-offset set by 2 permutes residues, so doubling also preserves full prime-tuple admissibility. Conversely an all-even physical driver word has an all-even top row by the inverse triangular Pascal map, and dividing the row by 2 preserves admissibility as well. Therefore the odd-to-one capacity *within the all-even-driver class* is exactly max(2Z_0−1,2Z_1,0), where Z denotes the separate best physical zero capacities in the class of rows being tested (all nonnegative rows, or admissible positive rows). This provides a way to combine the two parity registers without dropping the mark.

## Zero has a cheaper exact obstruction than an unnamed singleton

The physical final readings are b,b,0 for width s≥4. On the nonnegative line the only preimages of zero under F_b² are {0,2b}. Therefore if a step-two interval of two or more points is still alive, it must be {0,2}, with b=1. The preceding fold can send at most three points of a single rail into {0,2}: their preimages are (e−2,e,e+2), after clipping to the nonnegative rail. So the *last four* drivers can reset at most three points to zero, and the zero-capacity is at most 3·2^(s−4). This condition is special to the specified target. The [periodic two-driver core](https://github.com/eliottcassidy2000/math/commit/747d1ce475721ddf56a8115d9eea21590d70f191) is useful as an obstruction for abstract streams, but a nonconstant two-driver repeat cannot be the entire terminal physical suffix: even its last three entries violate b,b,0. A terminal guard is essential before using that core as a prime model.

## Exact small capacities with every local prime obstruction

A positive row g is admissible iff for every odd prime q≤s+1, its s+1 offsets 0,2g_0,2(g_0+g_1),… miss a class modulo q. There are at most s+1 offsets, so larger primes cannot obstruct; parity is automatic. Equivalently at q=3 the nonzero gap residues must alternate as directed steps between the two visited classes. This gives an unconditional upper bound for any consecutive-prime packet starting above s+1, not an assertion that all admissible rows occur in the primes.

| Width | Zero, no wheel (even / odd) | Zero, full wheel | Any singleton, full wheel |
|---:|---:|---:|---:|
| 4 | 3 / 3 | 3 / 3 | 6 / 6 |
| 5 | 6 / 6 | 5 / 6 | 11 / 12 |
| 6 | 11 / 11 | 11 / 11 | 22 / 22 |
| 7 | 22 / 22 | 22 / 22 | 44 / 44 |
| 8 | 43 / 43 | 43 / 41 | 84 / 85 |
| 9 | 86 / 86 | 86 / 86 | 172 / 172 |
| 10 | 171 / 171 | 169 / 171 | 342 / 342 |
| 11 | 342 / 342 | 341 / 342 | 683 / 684 |

The [replay](https://github.com/eliottcassidy2000/math/commit/a30a18e58aab8d72289875e71048f42c5b6b7172) uses the exact two-endpoint update for early folds, then enumerates signed predecessor lifts of each possible terminal profile. At all tested N, the last pair must receive exactly two points for zero (N>2^(s−3)), or exactly three points for an unmarked reset (N>2·2^(s−3)). Under the same bounds no earlier fold can fail to shrink, so its driver must be strictly interior and the exhaustive search is finite. Universality of the envelope is not affected by this finite search restriction: it only filters out driver words that cannot realize the tested large N. Monotonicity then certifies maxima by descending from the known physical bound. Hadamard’s backward interval method also gives a direct independent way to check each returned driver’s capacity without expanding its fiber.

For the unmarked target, mod 3 already gives the displayed full-wheel maxima. At width eight, the odd upper bound 85 is also achieved by the doubling identity from a wheel-admissible even zero capacity of 43. The 86th point cannot be recovered by a noneven driver word either, by the exhaustive wheel upper bound. The same doubling identity realizes all odd-rail full-wheel maxima in the table, using the better of the two marked-zero phases. Admissibility remains a local criterion; this does not claim the capacity is attained by an actual consecutive-prime packet or control the prime-3 anchored apex.

**Archive transfer.** The [harmonic annuli](https://github.com/eliottcassidy2000/math/commit/ae0755feda6f902d78f9355e93ec81799d072ebb) test whether compatible boundary data lift to an entire surface; here the signed predecessor lift plays that role. The [fiber zipper](https://github.com/eliottcassidy2000/math/commit/a3e0b55e68e5bfd57ba7214bec248a77e8e2619e) keeps only data that are reconstructible or explicitly recorded; the midpoint identity reconstructs the missing parity phase rather than averaging it away. The [fixed Egyptian slice](https://github.com/eliottcassidy2000/math/commit/5a57fc5595f2525a51743fcf00693834d8896f80) works with exact CRT tests before asymptotics; the full wheel here is likewise complete for local admissibility, not a statement of occurrence.
