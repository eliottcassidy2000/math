# Odd-to-odd return switches at separated lengths

[Neményi's adjacent odd comparison](https://github.com/eliottcassidy2000/math/blob/e3575a2c982348d5fb158c922a33b4e9eb767e9b/research/nemenyi-gold32-odd-odd-switch-critical-scale.md) compares the lazy symmetric walk's returns at n and n+2. Here the longer odd length m can be proportional to n, or much larger. Let R_j(q) be the j-step return probability with step probabilities q/2,1-q,q/2, and put epsilon=1-q.

**Proportional lengths.** If n,m are odd, n grows, and m/n tends to rho>1, then for all sufficiently large n there is exactly one tie with 0<q<1. It satisfies n epsilon→c_rho, where c_rho is the unique positive root of
```
(1-exp(-2c_rho))/(1-exp(-2 rho c_rho)) = rho^(-1/2).
```
For smaller positive epsilon the longer walk wins; for larger epsilon the shorter walk wins. As rho decreases to 1 the constant tends to the adjacent-odd constant c satisfying exp(2c)=1+4c. As rho grows, c_rho is asymptotic to 1/(2 sqrt(rho)).

**Widely separated lengths.** If m/n→infinity and n still grows, there is a tie at epsilon=(1+o(1))/(2 sqrt(n m)). More precisely, for fixed b>0 and epsilon=b/sqrt(n m), the return ratio R_n/R_m tends to 2b. This proves a crossing on that scale without claiming global uniqueness in the widely separated case.

## Proof

Condition on the number J of inactive steps. With odd j only odd J contributes, and the conditional probability is the ordinary symmetric return r_(j-J), where r_(2k)=binom(2k,k)/4^k. For epsilon=c/n, m/n→rho, and c in a compact interval in [0,infinity), the binomial J tends to Poisson with mean c or rho c. On each fixed J, sqrt(2 pi j) r_(j-J) tends to 2. Uniform integrable control follows from boundedness for J<=j/2 and an exponentially small binomial upper tail for J>j/2. Thus
```
sqrt(2 pi n) (R_n - R_m)
  -> F_rho(c) = 1-exp(-2c) - rho^(-1/2)(1-exp(-2 rho c)).
```
The convergence is uniform with one c derivative on each compact interval: for a binomial expectation, differentiation gives j/n times the expectation of the forward difference of its summand under Bin(j−1,c/n), to which the same bounded-region and tail estimates apply.

The derivative 2 exp(-2c)−2 sqrt(rho) exp(-2 rho c) is negative initially and changes sign exactly once, while F_rho starts at zero and tends to 1-rho^(-1/2)>0. Hence there is exactly one positive simple zero and uniform derivative convergence excludes extraneous local zeros, including near c=0. To rule out distant zeros, first for c>=C fixed and c=O(log n), the same leading formula holds uniformly with m/n in place of rho and error o(1): restrict J to at most (log n)^2, approximate the central binomial factors uniformly there, and use exact odd mass (1−(1−2epsilon)^j)/2. Choosing C large gives positive difference throughout. For larger c use the [odd-to-even threshold ladder](https://github.com/eliottcassidy2000/math/blob/937d3356a1c2637def38f17e708281b32369e345/research/cauchy-gold32-lazy-walk-return-threshold-ladder.md): once epsilon>=1-q_n, all successive return differences from time n onward are nonnegative (and even-index differences strictly positive). That cutoff satisfies n(1−q_n)=O(log n). This gives global uniqueness for proportional lengths.

For rho near 1, divide F_rho by rho−1 and take the limit, obtaining (1−(1+4c)exp(-2c))/2; strict signs on either side trap c_rho. For rho large put c=b/sqrt(rho): sqrt(rho)F_rho tends to 2b−1. Its signs trap c_rho and explain the separated scale.

For the widely separated assertion, n epsilon=b sqrt(n/m)→0. The one-inactive-step term is asymptotically n epsilon sqrt(2/(pi n)), and all higher odd terms are relatively negligible: on J<=n/2 use r_(n-J)=O(n^(-1/2)) and Pr(J>=3)=O((n epsilon)^3); the tail J>n/2 is smaller still. Meanwhile m epsilon→infinity and epsilon→0, so the odd binomial mass tends to 1/2, J/m→0, and the same conditional central-binomial estimate gives R_m~1/sqrt(2 pi m). The ratio tends to 2b. Continuity produces crossing points between b=1/2−eta and b=1/2+eta for each fixed eta>0, and one can choose a sequence of crossing points tending to b=1/2.

## Archive transfers

- [MRB edge rarity](https://github.com/eliottcassidy2000/math/blob/6ca3e5f5b7420a0e850b9a70532306adf28bdcee/05-knowledge/results/mrb_zero_edge_log_cubed_rarity_20261210.md): different observed windows have different critical scales. Here the intrinsic scale changes from 1/n to 1/sqrt(nm) as the length ratio escapes.
- [Marked Pell tensor](https://github.com/eliottcassidy2000/math/blob/6ca3e5f5b7420a0e850b9a70532306adf28bdcee/research/collatz-pell-quadratic-tensor-scalar-alias.md): retain a term that a one-number summary discards. Here the odd-inactivity probability multiplies the conditional return; replacing it by 1/2 in both walks would miss the switch.
- [Per-component Watson control](https://github.com/eliottcassidy2000/math/blob/2472660ac7fe9e6dce3d37b810872b832c15dea0/01-canon/theorems/THM-1665-the-per-component-watson-lemma-and-its-gauge-invariance.md): control contributions in their own scales before comparing totals. The separated regime uses a one-inactive term at the short length and all odd terms at the long length.

This is a statement for the abstract lazy walk in the gate model, not a realization theorem for larger Gold32 charts.
