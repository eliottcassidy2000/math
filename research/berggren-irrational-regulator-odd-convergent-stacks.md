# Near-resonant shared cutoffs decompose into odd convergent stacks

The [common-cutoff test](https://github.com/eliottcassidy2000/math/blob/659859033c675e66dcb75f89f65e95b886fa69c6/research/berggren-two-twist-shared-cutoff-regulator-ratio.md) gives the necessary inequality |αk−l|≤C/k with k,l positive odd and α=sqrt(R_1/R_2). The [rational odd/odd case](https://github.com/eliottcassidy2000/math/blob/bb1fdc4e80104d8ea97f58fda84f31274d55280f/research/berggren-odd-odd-regulator-resonance-local-height-overlap.md) yields actual order-sqrt(T) overlap. Here is an exact arithmetic screen for the irrational case, between that resonance and the badly approximable case. It counts *candidate shell pairs*, not actual overlaps of their height windows.

Fix α>0 irrational, C>0 and k≤K. Set D₀=floor(sqrt(2C)). Apart from O_C(log(2+K)) pairs, every candidate is in a stack at a **convergent with odd numerator and odd denominator**. More precisely, for each positive odd/odd convergent p_j/q_j, set
```
A_j = min(K/q_j, sqrt(C/(q_j·|q_j α−p_j|))).
```
The exact number contributed with gcd(k,l)>D₀ is the number of positive odd d in (D₀,A_j]. The shell indices are k=dq_j and l=dp_j. If C<1/2 there is no residual term: this formula counts every candidate. Thus a close convergent of an inadmissible parity type cannot contribute a long stack, regardless of its approximation quality.

**Proof.** Reduce l/k=p/q and let d=gcd(k,l), itself odd. The inequality becomes q·|qα−p|≤C/d². If d>D₀ this is strictly less than 1/2, so Legendre's continued-fraction criterion makes p/q a convergent. Conversely the defining bound on d, together with oddness, gives exactly the candidates at that convergent. For d≤D₀, the reduced fractions in Q≤q<2Q lie within C/Q² of α, and unequal fractions in that dyadic interval are at least 1/(4Q²) apart. Hence each interval contains O_C(1) such fractions, and each has only O_C(1) allowed small d. No statement about actual parent phases is used.

**Rate transfer.** Suppose the irrational ratio has a uniform Diophantine bound |α−p/q|≥c q^(−μ) for some μ>2 and c>0. Then
```
candidate pairs up to K = O_(C,c,μ)(K^(1−2/μ)).
```
Indeed a stack is O(min(K/q,q^((μ−2)/2))). Split the convergent denominators at q=K^(2/μ): q_(j+2)≥2q_j makes the sums on both sides geometric toward the boundary, giving the stated power, which also absorbs the residual logarithm. For μ=2 with a uniform c there are only O(log(2+K)) candidates. Each candidate can contribute only bounded overlap length by the fixed-rank-one window law. With K=O(sqrt(T)) the bound becomes O(T^(1/2−1/μ)) for the integrated fixed-lag overlap. In particular an irrational ratio of irrationality exponent two would give O_ε(T^ε) for every ε>0, without assuming bad approximability. No such Diophantine exponent is asserted for any named pair.

**Why a general logarithmic count is too optimistic.** A convergent's normalized error q_j·|q_j α−p_j| is between 1/(a_(j+1)+2) and 1/a_(j+1). A sufficiently large next partial quotient at an odd/odd convergent therefore creates a stack of order min(K/q_j,sqrt(a_(j+1))) arithmetically eligible pairs (C fixed). Choosing all partial quotients odd cycles the convergent vectors through all three nonzero mod-two directions; one can choose the odd partial quotients after the odd/odd points arbitrarily large. Thus these stacks can outgrow the logarithmic candidate bound for general irrational α. This example constructs no regulator ratio and proves no actual parity-window overlap.
