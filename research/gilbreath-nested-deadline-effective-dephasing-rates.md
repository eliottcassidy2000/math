# Effective convergence for the attaining nested deadline schedule

[Shannon's schedule](https://github.com/eliottcassidy2000/abstract-structures/blob/75891e775584f07bf4e78a17b30a3088cc6c0d5d/abstract-concepts/gilbreath-nested-deadlines-attain-universal-infimum.md) splits a longest gap at depth j in proportions p_j=1/2+1/(4√j), q_j=1−p_j. At budget n its three normalized prices—capacity deficit, largest log gap, and [actual worst-prior interval information loss](gilbreath-nested-output-sharp-universal-worst-prior-loss.md)—reach their sharp limits with error O(√(log log n/log n)). This is for fixed log span and the supplied synthetic continuum channel.

## Quantitative circular phase

Set h=log 2. A size-biased branch has independent log steps Y_j equal to −log p_j and −log q_j with respective probabilities p_j,q_j. Their gap d_j=log(p_j/q_j) belongs to [1/√j, (4/3)/√j], and p_jq_j≥3/16. At nonzero integer frequency k modulo h,
```
 |E exp(2πikY_j/h)|² = 1−4p_jq_j sin²(π k d_j/h).
```
For j≥C_h k², sin x≥2x/π on the relevant range, giving modulus at most exp(−3k²/(2h²j)). If 1≤k≤r^(1/4), sum over j≥C_h sqrt(r) through r: the coefficient of k² log r tends to 3/(4h²)>1, so the Fourier factor is O(r^(−k²)). If r^(1/4)<k≤c_h sqrt(r), with c_h small, the last half of the steps alone gives exp(−c k²). The [Erdős–Turán interval discrepancy bound](https://www.renyi.hu/~p_erdos/1948-03.pdf) at cutoff floor(c_h sqrt(r)) gives O(r^(-1/2)) discrepancy for S_r mod h, uniformly under rotation. Its probability-measure version also follows by approximating the finite atomic law by equal-weight empirical measures.

## Keep the rate through the first crossing

For threshold T put r=floor(T/h) and d=r−ceil(C log r). The mean of S_d is dh+O(log r), and the sum of squared step ranges is O(log r). The exponential moment bound for a centered bounded variable (at most exp(s² range²/8)) shows that, for large fixed C and C', except with probability O(r^(-2)), both the true crossing and the exactly dyadic crossing from S_d occur within the next M=ceil(C' log r) steps. All increments are bounded below by a positive constant.

Let U be the largest deviation from perfect h-spacing in the next M steps. This future block is independent of S_d. Its mean drift is O(M/r), and the L² maximal inequality for centered sums gives E U=O(√(M/r)). Conditional on U, the probability that (S_d−T) mod h falls within U of an endpoint or of a specified overshoot cutoff is O(U)+O(r^(-1/2)) by the circular discrepancy. Off those arcs and the exceptional event, the actual overshoot differs from the dyadic overshoot by at most U. Thus its distribution is within O(√(log r/r)) of Uniform[0,h] in Kolmogorov distance. This controls exact ties as well, by the continuity of the comparison law.

## Three rates at every insertion budget

At a threshold t with n_t gaps l_i in unit log length,
```
 e^(−t)n_t = E exp(O_t),
 e^(2t) sum_i l_i³ = E exp(−2O_t).
```
The errors from 1/h and 3/(8h) inherit the same rate by bounded variation. The total length tied at t is P(O_t=0), so partial tied batches change these factors by at most the same error. With t=log n+O(1) and ε_n=√(log log n/log n), this gives n M_n=1/h+O(ε_n) and n² sum_i l_i³=3/(8h³)+O(ε_n). The cubic log-weight expansion transfers the latter to the capacity deficit.

At fixed log span L the reconstruction upper bound gives nD_n≤L/(e h)+O_L(ε_n) for actual worst-prior information loss. For the lower bound, take a sufficiently large constant multiple δ of ε_n. The uniform overshoot bound leaves ≫δ mass in bins of strictly positive overshoot at most δ, even after discarding tied bins. They give ≫nδ bins of length at least exp(−δ)M_n. Spread the prior over their 1/e coverage points and reserve a top atom α=(nδ)^(-1/2). The selected-bin KL comparison bounds the marginal correction by O_L(1/(α n² δ)); the atom costs O_L(α/n). Both are o(ε_n/n). Thus nD_n=L/(e h)+O_L(ε_n) as claimed.

The quantitative step is to average the future maximal error independently of the already accumulated phase. Charging the entire short block's deterministic worst case loses an extra square root of the logarithm. No effective assertion is made about a discrete prime-height menu.
