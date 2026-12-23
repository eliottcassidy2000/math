# Sharp smaller-window convolution tariff for Young levels

Circular pass 34, directory 000196. Source levels.tex decomposes the action on ordered ℓ-tuples as Young-level representations ω_k with multiplicity binom(ℓ,k) for ℓ<=n/2. We use this representation identity as premise and sharpen its low-level moment budget, not the full symmetric-group diameter theorem.

For a positive-definite probability measure ν on S_n, let b_k(ν)=tr ω_k(ν)>=0 and T_t(ν)=1+∑_{k=1}^t binom(t,k)b_k(ν). Let B=T_t(ν)-1. For an integer convolution power j>=1 the PSD eigenvalue inequality tr A^j <=(tr A)^j gives b_k(ν^{*j})<=b_k(ν)^j. For any subset I of the common levels k<=min(s,t),
```
sum_(k in I) binom(s,k)b_k(ν^{*j})
 <= B^j max_(k in I) [binom(s,k)/binom(t,k)^j].
```
Indeed m_k=binom(t,k)b_k are nonnegative and sum <=B. Bound the weighted sum of m_k^j by its largest weight times (sum m_k)^j. This uses the shared budget once, instead of allowing every level to spend the entire B independently.

**Sharp smaller-window law.** For 1<=s<t<=n/2,
```
T_s(ν^{*j})-1 <= (s/t^j) (T_t(ν)-1)^j.
```
For 1<=k<=s, binom(t,k)>=t, and binom(s,k)/binom(t,k)<=s/t by the product formula. Their combination gives the maximum s/t^j, attained at k=1. This constant is sharp for every sufficiently small prescribed B>=0: use the standard (n-1)-dimensional Young representation and a real unit vector v, and choose
```
ν(g) = [1+ε(n-1) <v,ρ(g)v>]/n!,
0<=ε<=1/(n-1).
```
The measure is nonnegative, sums to one, and by matrix-coefficient orthogonality its Fourier transforms are the trivial scalar 1 and the standard rank-one projector ε vv^T, with all other nontrivial representations zero. The standard level has multiplicity one in ω_1. Thus T_t-1=tε and T_s(ν^{*j})-1=sε^j, equality. For s=t the analogous maximum is 1 at k=t, so the smaller window genuinely supplies the contraction rather than a formal power law at the original window.

**Growing-window head.** In the source's window t<=s<=41t/40, the low levels k<=floor(t/4) satisfy max C(s,k)/C(t,k)^2=s/t². The successive ratio is (s-k)(k+1)/(t-k)^2, <1 until that cutoff by k+1<=t/4 and t-k>=3t/4. Therefore its low-level charge when B<=1 is at most s/t²<=41/(40t), improving the source's 2/t estimate for that part alone. If a larger trace T_ell(ν^{*j}) is available with ell>=s, one can combine
```
head <= B^j max_(k<=K) C(s,k)/C(t,k)^j,
tail <= (T_ell(ν^{*j})-1) max_(K<k<=s) C(s,k)/C(ell,k)
```
using one common split K. The first maximum spends the smaller trace once; the second spends the larger trace once. This is a trace-transfer inequality only, no new full group diameter proof.

Archive: Cayley chart versus named leg fiber (a readout hides nonlinear levels), crossed leaf fans and relative hub permutation (preserve the named permutation), common projected-space symmetric nullity weights (one pooled budget per actual overlap). Gauss's conditioned tournament moments give another case where the first newly visible level needs one named coefficient rather than a separate budget for each shape.
