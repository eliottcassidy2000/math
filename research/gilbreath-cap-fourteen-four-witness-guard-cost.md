# The cap-14 guard budget at four witnesses

For the 66 extremal cap-14 templates, the [high-redundancy guard replay](https://github.com/eliottcassidy2000/math/blob/b1736e16dc9f7be357d9df29af48f03ea8af37e2/research/gilbreath-cap-fourteen-exact-high-redundancy-guard-cost.md) extends to t=4, i.e. three erased odd-prime checks. The exact additional-prime histogram is

- 1158 primes: 2 templates.
- 1159 primes: 4 templates.
- 1160 primes: 8 templates.
- 1166 primes: 6 templates.
- 1167 primes: 28 templates.
- 1168 primes: 18 templates.

The residual-capacity lower bound in that note is attained on 56 templates, and 10 incur exactly one lost new-prime credit. The old-prime overcounts are already removed by the residual capacities. For t=3, all templates fail even with a loss allowance of two beyond the clipped-old lower bound; exact costs at t=3 are not asserted.

## Replay change

Keep the candidate lists for each new sharing prime p with all groups of size at least m_p−2, where m_p is the maximum group size. Replace the capacity by max(0,4−c_i) after retaining the same old phase mod 89#. In the recursion, for a group G calculate A as the elements of G with positive residual capacity. The charge against the maximum possible credit m_p−1 is m_p−|A|; retain only charges fitting the residual loss allowance. Decrement capacities on A, recurse, and backtrack. Also allow skipping the prime, with charge m_p−1. Pick the prime with the fewest live choices. A budget of zero succeeds 56 times; a budget of one succeeds all 66 times. The returned cost is the clipped-old lower bound plus the least successful allowance. For the t=3 non-saturation assertion, use capacities max(0,3−c_i) and loss allowance 2, giving no solutions. This branch logic considers every possible choice within the stated loss allowances; omitting a smaller group cannot make up its already lost credit.

This is a count of supplementary CRT guard primes, without any assertion about the marked sites being prime.
