# Invisible flags make a single visible endpoint flag cheap

The [literal single-flag bound](https://github.com/eliottcassidy2000/math/blob/77f23e2a1ab4cb664e3aedfcff2e32975f076a27/research/gilbreath-single-early-flag-exact-height-barrier.md) and [half-time Kummer test](https://github.com/eliottcassidy2000/math/blob/4de46c89241d33d92e3065c53ee084587447f88f/research/weil-gilbreath-half-time-carry-exact-kummer-read-budget.md) leave a different question if flags divisible by the precision are permitted. This resolves that question at the **left endpoint**, at every depth, for even or odd moduli. It is not an upper bound on the late terms.

Let D be absolute adjacent difference and F_t(i)=max(0,x_t(i)-x_t(i+1)). Take seed length 2h+1, h≥2, and modulus M≥2. Require the only nonzero early flag modulo M (times 0 through h−1) to be 1 at (h−1,0). The exact minimum seed height, meaning the largest entry of the nonnegative integer seed, is
```
min(M, binom(2h−1,h−2)).
```

## Two pulses on the right supply the endpoint clock

Number source cells from zero. Put M at source addresses 1 and h, and zeros at all remaining addresses except 0. The right-hand tail beginning at address 1 evolves independently of source address 0. Divide it by M: it is a binary tape with pulses at relative addresses 0 and h−1. Thus D acts on it as XOR, and its leftmost value is 1 up through depth h−2 and 0 at depth h−1. This follows by the binomial formula modulo two: the first pulse always contributes 1, and the second enters only at its own depth, also with coefficient 1. Every right-tail flag is divisible by M, irrespective of its sign.

Put 1 at source 0 for odd h and M−1 for even h. Until depth h−2 the neighboring cell has value M, so the boundary values at source index 0 alternate between 1 and M−1, with no negative flag. At depth h−1 the neighbor drops to 0, the left endpoint is 1, and its negative flag is exactly 1. For M=2 the alternation degenerates to a constant 1, with the same conclusion. The height is M. Direct replay checked 1,548 depth/modulus pairs (h=2,…,130 and twelve moduli from 2 to 127, including odd and composite ones).

Conversely if the seed height is strictly less than M, all later values and flags are also strictly less than M, because D never increases the maximum. In that range, the requirements modulo M reduce to the literal single-unit-flag problem. Its sharp endpoint lower bound is binom(2h−1,h−2), with an explicit matching construction. Taking the better of the two constructions proves the displayed minimum. This gives a bounded-height necessity witness for the **constant coefficient** in the half-time stencil congruence, not every offset coefficient.

## An admissible consecutive-prime template, conditionally realized

A positive half-gap template is obtained by adding M to every seed entry. This does not change any differences (including the initial comparisons) and raises the maximum half-gap to 2M. For a specified flag modulus m, choose M divisible by m and by every odd prime up to 2h+2. Let the prime offsets be the cumulative sums of **twice** the resulting half-gaps, including offset 0.

All offsets are even. At each odd prime dividing M they occupy at most two residue classes: all gaps except the initial one are divisible by that prime. At any larger prime not dividing M there are fewer offsets than residue classes. So the translated prime pattern is admissible. To require consecutiveness within its span, choose a separate auxiliary prime larger than the span for every unmarked offset. Use CRT to place the start in a progression making each such offset composite (ignore finitely many small starts). The marked forms are nonzero modulo these auxiliary primes, and remain admissible at every other prime. The [Dickson prime-tuples conjecture for admissible linear forms](https://www.cambridge.org/core/services/aop-cambridge-core/content/view/B49458BB98CB2D9C93ACF3BB09D7F2393E578A/S0010431X16007296a.pdf/dense_clusters_of_primes_in_subsets.pdf) consequently predicts infinitely many consecutive-prime realizations at each fixed h,m. This is **conditional**. It does not produce actual prime windows or a uniform estimate as h and m vary. The synthetic height M result does not need that wheel enlargement.

The [bounded-height dyadic stretch example](https://github.com/eliottcassidy2000/abstract-structures/blob/309877f5279e5750b03822ffd95cbef9e3e5a332/abstract-concepts/moore57-grid-physical-fault-tariff-typed-cycles-and-gilbreath-stretch.md) coexists with many early flags and distinguishes an aggregate. The construction here isolates *one nominated visible flag*, but only at the endpoint. The next question is whether every interior address can be isolated at comparable height.

## Actual-prime finite check

Sieved all primes from 3 through 12,000,000. For each indicated (M,h), tested every complete window of 2h+1 consecutive half-gaps for the stated flag residues. Three examples achieving an actual final unit flag are:

| M | h | matching windows | minimum height | first prime of a minimum witness | last prime |
|---|---|---|---|---|---|
| 2 | 8 | 1 | 17 | 2,556,689 | 2,556,997 |
| 4 | 4 | 3 | 13 | 4,339,169 | 4,339,289 |
| 8 | 3 | 7 | 9 | 2,514,257 | 2,514,331 |

For M=2,h=8 the half-gaps are [12,13,11,15,1,5,9,9,9,7,3,15,3,15,17,7,3], tiny compared with the literal bound of 5,005. No window matched at (2,9), (4,5), or (8,4) in this finite prefix. These are not realizations of the synthetic two-pulse template, nor a bound on occurrence at deeper rows. To replicate the filter on any window: for each row t<h, test every drop d>0, reject d mod M nonzero except at t=h−1 and address zero, where the drop must be positive and congruent to 1; replace the row by adjacent absolute differences. The table tests residue 1; the three displayed witnesses also have integer drop exactly 1.
