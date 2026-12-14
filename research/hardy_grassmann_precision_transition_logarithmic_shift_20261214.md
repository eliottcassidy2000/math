# The precision reversal window has a logarithmic shift and bounded width

Both [coefficient comparisons](https://github.com/eliottcassidy2000/math/blob/808b95d642b2b2ccae3907f1b33bf363e2bd4d82/research/hardy_grassmann_odd_precision_sharp_entropy_transition_20261214.md) and the [parallel entropy proof](https://github.com/eliottcassidy2000/math/blob/64c3425bf955fa99c76dbcb44112a3935f4661f0/research/grassmann_nonbinary_circuit_norm_entropy_transition_20261214.md) locate the leading transition at α_q m, where F_q(x)=h(x)+x log q−log(q−1) vanishes at α_q. The final alternating run over fixed q≥3 actually contains
```
(1−α_q)m − (3/(2 log(q(1−α_q)/α_q))) log m + O_q(1)
```
nonzero readouts ending at precision em, where q=p^e. In particular the last transition is confined to bounded distance from the *shifted* location, not just to an O(log m) band around the unshifted location.

Use n=a/e−1 and M_n, C_n for the main coefficient after sign change and the positive circuit correction, with the common normalization removed as in the first proof. In a fixed small neighborhood of α_q, the termwise binomial sandwich bounds M_n above and below by fixed positive multiples of binom(m,n)q^n. Indeed the lower factor (m−n)(m−n−1)/(m(m−1)) stays bounded away from zero, the subtracted term is exponentially smaller, and q^(1−m)A_(n−1) is negligible. In the same neighborhood C_n is between fixed positive multiples of m(q−1)^m. Uniform Stirling therefore gives
```
log(M_n/C_n) = m F_q(n/m) − (3/2) log m + O_q(1).
```
The two contributions to 3/2 are the binomial prefactor m^(−1/2) and the factor m in the correction. Set s_q=F'_q(α_q)=log(q(1−α_q)/α_q)>0. Within O(log m) of α_q m, Taylor's formula replaces mF_q(n/m) by s_q(n−α_q m)+o(1). Hence, outside a fixed-width window centered at α_q m+(3/(2s_q))log m, the upper side has strict alternating signs and the lower side has positive gaps. Beyond the O(log m) neighborhood the earlier entropy comparison completes the upper range; the positive plateau closes the run. On the lower side two consecutive positive gaps suffice to bound the run from above. This derives the stated count; the O(1) includes the two parities and integer rounding.

For q=3 the coefficient of log m subtracted from the run is 0.587488. At m=100, 400, and 1000 the exact run lengths are 79, 321, 807; the shifted prediction (before the bounded term) gives 78.37, 320.76, 806.65. All logarithms in the asymptotic formula are natural.
