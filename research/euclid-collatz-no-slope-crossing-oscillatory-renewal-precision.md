# Exact oscillatory prefactor for Collatz no-slope-crossing parity tapes
 
Independent reproduction of the existing forward phase theorem, with the first-hit jump decoder addendum below. This also connects [Fermat's complementary-tree dimension and register](https://github.com/eliottcassidy2000/math/commit/36062a43c23f64aa458e7fbbb43a320c43db42fe) after our reading of [Poveda's manuscript](https://alejandropovedaruzafa.com/wp-content/uploads/2026/12/Arxiv.pdf). The visible tape is a fair binary word, not a positive-integer orbit assertion. We obtain a sharp polynomial factor and a genuinely oscillating leading coefficient, not just exponential-scale entropy.

Let α=log(2)/log(3), q_n the probability that every prefix of length j≤n has at least αj ones, q_0=1. Write H(α) for binary entropy using natural logarithms, ρ=exp(H(α)−log 2)=0.965906553233..., θ=log(α/(1−α)), δ_n=ceil(αn)−αn, and
C=1/[(1−exp(−θ)) sqrt(2π α(1−α))].
Define b_n=q_n/ρ^n and the periodic function ψ(t)=exp(−θ(1−{t})) off integers, with any bounded value at integers. Then

    q_n = ρ^n n^(-3/2) [F({nα}) + O(n^(-1/2))],
    F(t) = C sum_(j>=0) b_j ψ(t−jα).

Here sum b_j<∞. In particular q_n=Θ(ρ^n n^(-3/2)). The coefficient does NOT tend to a constant; F has a downward jump of size C(1−exp(−θ))=1/sqrt(2π α(1−α)) at phase zero, and jumps of the same factor times b_j at the distinct points {jα}. This is a marked irrational rotation read, not a single universal asymptotic factor.

## 1. The renewal identity

For fair independent bits X_i, the centered walk S_n=sum X_i−αn has no zero at any positive integer time (α irrational). By the [Sparre Andersen fluctuation identity](https://doi.org/10.7146/math.scand.a-10407), writing f_n=P(S_n>0), the generating function for staying strictly positive satisfies

    sum_(n>=0) q_n z^n = exp(sum_(n>=1) f_n z^n/n).

Strict and weak agree here. This is a standard probability identity, not a Collatz-specific conjecture. Set a_n=f_n/(n ρ^n), A(z)=sum_{n>=1}a_n z^n, B(z)=sum_{n>=0}b_n z^n. Then B=exp(A).
For m=ceil(αn), Stirling at the initial mass of the binomial upper tail gives
P(Bin(n,1/2)=m) = ρ^n n^(-1/2) exp(−θδ_n)/sqrt(2π α(1−α)) (1+O(1/n)).
The ratio of successive masses tends to (1−α)/α<1 and is uniformly bounded away from one for all sufficiently large n. Summing with the geometric tail (the error is O(1/n) by the bounded second moment of the tail index) gives

    a_n = C ψ(nα) n^(-3/2) + O(n^(-5/2)).

Thus a_n=Θ(n^(-3/2)) and A(1)<∞.

## 2. A phase-sensitive convolution estimate
Expand b_n=sum_{m>=1} (a^{*m})_n/m! for n>0. Put T=A(1). In an ordered m-composition of n at least one part is ≥n/m, whose coefficient is O((m/n)^(3/2)). The other m−1 parts contribute at most T^(m−1). This proves
(a^{*m})_n <= O(n^(-3/2) m^(5/2) T^(m−1)).
Summation divided by m! shows b_n=O(n^(-3/2)), and a_n alone gives the matching lower bound.

Now retain compositions with a unique large part >n/2. In the exponential generating expansion their exact total is sum_{0<=j<n/2} b_j a_(n−j): for each m there are m possible distinguished positions and the factorial cancels. For the remaining compositions, choose a maximal part ≥n/m; all other parts have sum≥n/2, hence some second part is ≥n/[2(m−1)]. Bounding the maximal coefficient by O((m/n)^(3/2)) and the summed tail of a second coefficient by O(sqrt(m/n)) gives O(n^(-2) poly(m) T^(m−2)); factorial summation makes the total O(n^(-2)). This also covers m=2 equal parts, and m=1 has no residual. Therefore

    b_n = sum_{j<n/2} b_j a_(n−j) + O(n^(-2)).

Insert the asymptotic for a_(n−j). Replacing (n−j)^(-3/2) by n^(-3/2) has total error O(n^(-5/2) sum_{j<n/2} j b_j)=O(n^(-2)); the omitted tail sum_{j>=n/2}b_j=O(n^(-1/2)) has the same error. This proves the formula for F with the stated uniform error. The values at integer arguments of ψ affect only an omitted index j=n, so no convention issue.

Since sum b_j=e^{A(1)} and ψ is bounded, the series for F converges uniformly to a regulated bounded-variation function (the variation is bounded by the sum of variations). At t=0 every j>=1 summand is continuous there by irrationality; the j=0 summand drops by C(1−exp(−θ)). The phases {nα} visit both sides of zero arbitrarily close, so n^(3/2)ρ^(-n)q_n has at least two distinct subsequential limits.

## 3. First crossings are a different read
On step n, the first crossing is possible only when ceil(αn)>ceil(α(n−1)); otherwise both extensions of every surviving prefix survive, exactly q_n=q_(n−1). The allowed crossing phases are {nα}<α. Thus the normalized first-hit probability is a DIFFERENT phase function, ρ^(-1)F(t−α)−F(t), with the same O(n^(-1/2)) error; it vanishes on the no-increment phases in the exact finite clock. This emphasizes the first-hit versus surviving-wall distinction in the Gilbreath programme.

## 4. Replay (rescaled form avoids exponentially small floating point)
Use α, θ, ρ as above. Set b0=1. Calculate w_n=f_n/ρ^n by log-factorial evaluation of the first binomial tail term and geometric ratios for the rest. The exact recurrence is n b_n=sum_{j=1}^n w_j b_(n−j). For example, rescaled n^(3/2)b_n at n=2108 (δ≈0.00007947) is 11.00356; n=2593 (δ≈0.99914899) gives 10.22133; n=4216 (δ≈0.00015894) gives 11.11030; n=4701 (δ≈0.99922846) gives 10.29953. These numerical values illustrate the predicted limiting jump 0.82673256, not proof of it.

## 5. Archive bridges
- [Sturmian circles of the Collatz map](https://github.com/eliottcassidy2000/math/commit/a13613de0e10774b862d5743e2b1ce872449c6dd): the critical slope defines the marked irrational phase; the present result concerns the survival measure of all parity words, not the balanced words alone.
- [Minus-three elliptic rotation discrepancy](https://github.com/eliottcassidy2000/math/commit/d66efaf05af02ecaadf748b521fb2effae47b77e): a marked irrational rotation with discontinuous phase observable is different from a constant rate.
- [Prime-wheel one-mark width at 127](https://github.com/eliottcassidy2000/math/commit/b6345aad5a790cf0a8a76873eeb6fb9c26c331bf): the initial marker and the complete period support both need to survive; here the initial excess phase and heavy-tailed renewal weights both determine the leading coefficient.
- [Same-address Collatz budget](https://github.com/eliottcassidy2000/abstract-structures/tree/main/concepts/same-address-descent) warns why the affine carry and actual natural-number lift remain separate. [Poveda's preprint](https://alejandropovedaruzafa.com/wp-content/uploads/2026/12/Arxiv.pdf) similarly keeps the actual address decoder separate from the existence of small covers, but this renewal proof is wholly finite/probabilistic and is not an inference from his theorem.

Neither a vanishing slope-survival fraction nor its exact asymptotic excludes exceptional natural-number trajectories. The full Collatz conjecture is not proved.
\n
## Attribution and new first-hit refinement (following the newly surfaced earlier forward phase theorem)
The main survival prefactor and even the error estimate had already been obtained in the repo at [b9d24417](https://github.com/eliottcassidy2000/math/commit/b9d2441700454715e52528b4229748eba2a33980). The derivation above independently reproduces it; it is not a new survival theorem. The new contribution here is the phase-resolved first-hit *jump decoder*.

Write s_n for the survival probability (q_n above), h_n=s_(n−1)−s_n for the first slope crossing at n (n>=1), and g=1/sqrt(2π α(1−α)). Then

    n^(3/2) ρ^(-n) h_n = J({nα})+O(n^(-1/2)),
    J(t)=ρ^(-1)F(t−α)−F(t).

This is exact in the asymptotic sense. On the open nonincrement arc α<t<1, h_n=0 whenever {nα}=t; dense phase orbits and one-sided limits imply J is zero there at every continuity point and both one-sided limits. On 0<t<α, h_n is the probability a surviving (n−1)-prefix has exactly ceil(α(n−1)) ones, times 1/2 for the final zero. Rotating every such word at its minimum yields at least binom(n−1,ceil(α(n−1)))/(n−1) legal prefixes. Stirling then gives a uniform positive lower bound for n^(3/2)ρ^(-n)h_n at allowed first-hit phases (for n sufficiently large). Therefore J has strictly positive one-sided values on the open increment arc; endpoints can have jumps.

For jump Δ=right limit minus left limit, the uniformly convergent phase series gives

    ΔJ(0)=g,
    ΔJ({jα}) = -g ρ^(-j) h_j  (j>=1).

Indeed ΔF({jα})=-g A_j where A_j=ρ^(-j)s_j, and the shifted term contributes -gρ^(-1)A_(j−1) for j>=1. At phase zero there is only the unshifted jump, with opposite sign. Thus *every actual symbolic first-hit count is encoded by a single jump of the phase*, not just all survival counts via a Fourier inversion. Dense discontinuities are absent on the forbidden first-hit arc. Exact one-sided values, unlike finite precision numerical samples, are required. In consequence any fixed arithmetic progression of first-hit depths recovers the whole symbolic first-hit law from its exact asymptotic trace (dense irrational orbit yields all continuity values of J, and a regulated function has determined one-sided limits). This extends Riemann's radial decoder to the first-hit phase directly. Its Fourier coefficients are (ρ^(-1)e^(-2πikα)−1) Fhat(k), always nonzero by the existing forward phase theorem, so the same natural-boundary reasoning also applies. This is not a direct transfer of the large-cardinal theorem.

The earlier forward result also bounds the discrepancy between strict actual integer stopping and slope stopping by O(t^K 2^(-t)) using Matveev. Applying the same affine threshold bound for depths n−1 and n on the common sample interval [1,2^n] yields the first-hit phase for actual strict integer descent there, with an exponentially negligible correction; the jump decoder recovers SYMBOLIC counts, not the small analytic correction. The conjecture remains open.
