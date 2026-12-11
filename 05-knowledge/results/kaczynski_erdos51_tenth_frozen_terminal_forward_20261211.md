# The tenth inverse-totient rung and frontier-only donor repair

December 11, 2026. All five dyadic inverse-totient retention factors hold for every odd \(D\) with **\(v_3(D)\le10\)**, without bounding any other valuation. If \(j\) is the length of the initially absent prefix of \(5,17,257,65537\), then \(A(2^{k+t}D)\ge\lceil(2^{j+1}/(2^{j+1}+1))A(2^kD)\rceil\) for all \(k,t\ge0\), with \(A=|\varphi^{-1}|\). This strengthens [Gauss's ninth rung](gauss_erdos51_ninth_frozen_pair_terminal_charts_20261211.md). It is not a claim about least inverse ratios or a solution to Erdős #51.

## Finite chart cover, with only five masks per row

Use the absorbers \(3,7,43,1033,13,19\). Start from the Gauss default bank \(\{37,109,229,547,2029,3613,883\}\); add \(163=1+2\cdot3^4\) in its valuation-ten chart. The exact cover uses an initial terminal universe of fourteen primes
\[
 \{37,109,229,547,2029,3613,883,313,14197,5419,163,9829,42589,379\}.
\]
For each set \(F\) of high terminals (ones of exponent at least two) in that universe, its spent 3-budget is \(w(F)=\sum_{p\in F}v_3(p-1)\). If \(w(F)\ge4\) the remaining cap is six and the [six-stage proof](kaczynski_dyadic_totient_frozen_terminal_ladder_20261211.md) works with all these terminal powers fixed, since its variables avoid the entire universe. For all 73 sets \(w(F)\le3\), the [exact replay](../../04-computation/experiments/kaczynski_erdos51_tenth_frozen_terminal_forward_20261211.js) exhibits a bank avoiding \(F\) and valid at valuation cap \(10-w(F)\).

Two repairs at \(w(F)=3\) enlarge the universe: use 1009 for \(\{3613,5419\}\), and 13417 for \(\{547,3613,313\}\). **Frontier-only repair lemma:** if a new donor has positive debit and appears in a chosen chart only on branches of maximal inspected spend \(s\), its own new high branches need no new chart search. For a high set containing a new donor but spending at most \(s\), remove the fresh primes from that set: the old set then spends strictly less than \(s\), so its already chosen chart does not use any fresh donor. It still avoids all frozen primes and passes at the now-smaller residual cap. This proves the closure of both repairs simultaneously. The expanded universe is still disjoint from the six-stage variables.

The audit needs **five** Fermat masks per row rather than sixteen. For each \(j\), test the polynomial with just the first \(j\) simple Fermat switches free, giving shifts \(0,2,\ldots,2(2^j-1)\). Any extra free Fermat choices in a mask with that same prefix give a nonnegative sum of translations of this audited profile. Translation preserves the pairwise retention inequality (extend counts by zero at negative grades); summing the inequalities preserves the ratio for the entire mask. This checks arbitrary higher-power Fermat choices by fixing them in the external base as usual.

Across the final 107 frozen sets there are 59 distinct exact audits, 722,580 residual rows counted with branch multiplicity, and 3,612,900 applications of the five prefix masks with that multiplicity. For each input odd root, partition by its full high set and freeze those exact powers across all dyadic grades before choosing its bank. Every remaining terminal in that chosen bank is simple. Adding back the fixed contribution of the frozen powers and applying the ratio in each external base preserves the original free Fermat prefix and gives the claimed inequality by summing before rounding.

## Updated density of the undecided set

Intersect the previous 24-generator set from the [sixth-rung promoted-chart combination](kaczynski_dyadic_totient_frozen_terminal_ladder_20261211.md#sharpening-a-sixth-stage) with \(3^{11}\mid D\). Replace each divisor by its lcm with \(3^{11}\) and merge inclusion–exclusion by lcm; there are 24 minimal generators and 100 nonzero terms. The exact relative density of this remaining certificate gap among odd \(D\) is
\[
 \frac{726982800666018823627970915099133039428425385689080921113}
 {4427834795245290588017409159916351060623449531597611075042159369765507167}
 =1.641847165225472\ldots\cdot10^{-16}.
\]
This uses the older ordinary and promoted banks plus the new valuation theorem, and does not bound the density of actual retention failures by equality.

Fresh archive draws: the [two Pell clocks](https://github.com/eliottcassidy2000/math/commit/b8a7735ebde96685d22b9b6b9073acdd54df7e41) suggested separating the clock budget from the identity of the frozen prime; [polyhedral and tiling recursion carriers](https://github.com/eliottcassidy2000/math/commit/ca54caaf33a09a8205933f76dd415527f35301a3) suggested allocating repair only to the remaining boundary shapes; the [unique radical collision](https://github.com/eliottcassidy2000/math/commit/11c7ca4068afb4fcf2e0d19e137b7a996431d7c7) suggested promoting the exceptional pairs to explicit cases rather than changing all the passing charts.
