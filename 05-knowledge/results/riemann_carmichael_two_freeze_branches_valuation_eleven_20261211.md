# Two frozen-terminal branches extend to 3-valuation eleven

**PROVED for the two specified inverse-root pieces; not a global eleventh
rung.** The [tenth-rung proof](kaczynski_erdos51_tenth_frozen_terminal_forward_20261211.md)
proves a global statement through ten. This note checks two branches at
eleven, with all lower residual layers and other prime valuations included.

Let U=(37,109,229,547,2029,3613,883,313,14197,5419) be the original ten-prime
universe, and fix the exact powers of primes in U whose exponent in the
inverse root is ≥2. In each of the following two strata let F be exactly
the subset of such primes in U. The inverse counts restricted to that
stratum obey the five forward dyadic factors 2/3,4/5,8/9,16/17,32/33
(selected by the original missing Fermat prefix) for every odd D with
v₃(D)≤11 and every pair of forward grades.

| F | Spent v₃ | Simple bank after freezing | Full residual cap | Rows |
|---|---:|---|---:|---:|
| 3613 | 1 | 37,109,229,547,2029,883,5419,163 | 10 | 9,240 |
| 3613,5419 | 3 | 37,109,229,547,2029,883,313,14197,10837 | 8 | 13,824 |

The first row extends the identical tenth-rung chart, and uses the
[same four-debit donor](weil_totient_163_uncaps_simple_terminal_chart_20261211.md)
as the independently uncapped default branch. The second row replaces
the old donor recipe, drawing 10837 from the
[43-row single-donor classification](riemann_carmichael_43_row_single_donor_classification_20261211.md).
Its charge is 10837−1=2²·3²·7·43. By contrast, the tenth-rung 1009
bank (37,109,229,547,2029,883,1009) extended blindly to cap eight fails
on the two residual profiles (8,2,1,0,0,2) and (8,2,2,0,0,2), in absorber
order (3,7,43,1033,13,19). All five prefix masks fail on each. These are
chart failures, not true retention counterexamples.

For the proof, partition disjointly by whether the additional donor
163 or 10837, respectively, has exponent ≥2. In the high subpiece,
freezing it spends respectively four or two more factors of 3.
Either way, the combined frozen set spends five, so the residual has
v₃≤6. The [six-stage ladder](kaczynski_dyadic_totient_frozen_terminal_ladder_20261211.md)
uses no prime in U or either added donor; therefore it applies after
holding all these exponents fixed and removing their exact totient
contributions. In the other subpiece the displayed bank is simple,
and every fixed exterior base only lowers its budget. This last
point is why checking just the *top* residual 3-layer is insufficient:
at a fixed global v₃(D) even a frozen set of fixed debit can leave
different chart budgets after exterior contributions. The tests here
cover the full caps and retain the exact frozen powers as marks.
In both subpieces the original absent Fermat prefix stays free;
sum the inequalities before rounding.

### Reproduction

Use the function audit(term,lim) in the repository's
[ten-rung proof checker](../../04-computation/experiments/kaczynski_erdos51_tenth_frozen_terminal_forward_20261211.js),
whose typed absorber order is given above. Evaluate the following three
lines immediately after that function definition. This checks 115,320
row-mask pairs in the two passing charts, plus the negative control.

~~~js
console.log(audit([37,109,229,547,2029,883,5419,163],10)); // [0,9240]
console.log(audit([37,109,229,547,2029,883,313,14197,10837],8)); // [0,13824]
console.log(audit([37,109,229,547,2029,883,1009],8)); // [2,5670]
~~~

**Next test:** separate the residual 43/19 interactions in other
debit-three branches before adding more global terminal variables.
As in a marked metagraph, the absent move (the identity of the
frozen donor) is more informative than the total debit alone.
