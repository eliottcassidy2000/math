# Exact wheel span for constant-parity prime-gap tails

The [inverse endpoint census](https://github.com/eliottcassidy2000/math/blob/9f0f4d87edd39b9630d27fbea21f72181a112d46/research/gilbreath-pascal-plateau-inverse-prime-gap-primorial-fence.md) leaves a constant-parity tail of length at least N. If the heights vary, the literal two-level primorial bound need not hold. Here is an exact lower bound instead, using only an odd wheel and the retained parity, in the spirit of the [edge-drive wheel horizons](https://github.com/eliottcassidy2000/math/blob/66c67078705099433aae78342a5fea710a00bd63/research/gilbreath-mod3-edge-drive-and-wheel-saturation-horizons.md).

Let W be an odd squarefree wheel modulus, with sorted surviving lattice sites gcd(x,W)=1. For actual odd primes p above all primes dividing W, use x=(p−1)/2 and translate by (W+1)/2; then x lies on this wheel and the step distances are exactly the half-gaps. The goal is the minimum span S_e(L,W) of L positive steps all having parity e, with arbitrary legal starting site. This is exact for that finite wheel; it is a necessary span for any actual prime lift.

## Earliest legal site is optimal, even across a prescribed parity tape

For a fixed start, always take the least later surviving site with the required destination parity. Every other legal path has the same parity at the corresponding stage, and induction shows the greedy site is at or before that other site's position. Indeed the next site on the other path is later than the greedy current site and has the desired parity. Thus greedy minimizes all endpoints simultaneously. The proof also applies to a nonconstant prescribed tape. It does not solve feasibility with an upper cap on individual steps: a later current site can take a shorter step even if its landing is later.

* **Even parity:** greedy visits consecutive surviving sites of the starting parity. There are φ(W) of those in a distance 2W, so S₀(L+φ(W),W)=S₀(L,W)+2W. The long-run minimum half-gap mean is 2W/φ(W).
* **Odd parity:** cut the increasing survivor sequence into maximal runs of sites of the same parity. Greedy jumps to the first site of the next run and thereafter always follows run starts. Write c_i and d_i for the first and last site of run i. Among starts in a given run the best starts at d_i, since the first landing is independent of the start within that run. For L≥1 the exact span is min_i(c_(i+L)−d_i). If k(W) counts odd distances between cyclically consecutive totatives (including the wrap), there are k(W) runs per W. Translation by W reverses parity but preserves the run boundaries. Hence S₁(L+k(W),W)=S₁(L,W)+W, and the long-run mean is W/k(W).

## Adding a prime: an exact adjacent-odd recursion

Write b(W) for the number of wheel sites flanked by two odd survivor gaps. If q∤W is an odd prime exceeding the largest cyclic survivor gap of W, then

    k(Wq) = q k(W) − 2 b(W).

Before deleting the q-multiples the pattern is q copies of the old wheel. CRT deletes precisely one representative of each survivor type modulo W. Two deleted sites cannot be adjacent in the old wheel, since their distance would have to be a positive multiple of q. At a deletion, the adjacent gaps merge and their odd-gap count drops by two exactly when both gaps were odd, and by zero otherwise. The affected original gap pairs are disjoint, giving the formula without an independence approximation. When q does not exceed the largest gap, adjacent deletions can create additional interactions and the formula is not asserted.

## Exact finite spans

Each row reports the odd-run count, b(W), and the minimum sum of 64 half-gaps for the two parities. Both parities are included because complementing the two-level encoding can switch the low reference bit.

| W | k(W) | b(W) | even | odd |
|---:|---:|---:|---:|---:|
| 3 | 1 | 0 | 192 | 190 |
| 15 | 5 | 2 | 240 | 190 |
| 105 | 31 | 16 | 272 | 214 |
| 1155 | 309 | 168 | 294 | 226 |
| 15015 | 3681 | 2038 | 308 | 232 |

For W=15015 and primes greater than 13, a 64-position constant-parity tail spans at least 616 in prime values if half-gaps are even and 464 if they are odd. Equality here refers only to the wheel. To reproduce each row, enumerate totatives modulo W; from every one as starting point, repeat 64 times the smallest positive integer increment of the given parity whose landing remains a totative, and take the minimum of the sums. This optimizes the actual unsigned span of all legal wheel lifts, not merely the number of edits to a constant reference. It does not force the greedy survivors to be prime or prove the prime-2 leading wall.
