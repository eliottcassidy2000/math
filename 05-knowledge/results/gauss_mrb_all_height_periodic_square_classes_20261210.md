# The all-height MRB zero-edge exponent for every periodic twist

[Nemenyi's alternating calculation](https://github.com/eliottcassidy2000/math/commit/d96c6e53aeb3824b1876527db4e6c03620aab2da) saves the density of odd squarefree modes from the log-cubic cost. For a general period it is *not* enough to count active squarefree indices: a squarefree class whose squarefree index is inactive can still supply a free phase through its first active square multiple.

For a nonzero real mean-zero q-periodic twist, let A⊂{1,…,q−1} be the active discrete Fourier residues and let r be its random-phase edge. Put
```
α = r sqrt(2π/q),       ρ_A = |A|/q,
h_s = min{m≥1: s m² mod q ∈ A}  (∞ if none, and otherwise ≤q),
κ_s = (1/q) Π_(p∤q)(1−p^(−2))
       × Π_(p∥q, p|s)(1−p^(−1))
       × 1_{no p²|q also has p²|s},
ρ_P = Σ_(s mod q) κ_s/h_s².
```
The subscript P denotes one pivot per active squarefree class. With L=log(1/δ), the probability of a zero anywhere in the final vertical strip of width δ satisfies
```
log P_any(δ) = −[(ρ_A−ρ_P)/(6α²)] L³ + O_q,b(L² log L).
```
This is for the random-phase limiting field. It holds conditionally at fixed time x>0 when the strip width is √x δ, and for the usual uniform time mixture with width δ. The comparison per-unit expected zero count has leading coefficient ρ_A/(6α²). Both coefficients are positive: choose any active residue with infinitely many squarefree-kernel representatives, then each such kernel has both its pivot and its distinct active square multiple using the multiplier h_s+q. There is positive density of such representatives, since all active positive integers split into squarefree kernels in finitely many residue classes and each allowed residue class of squarefree kernels has the density formula below (a zero-density class occurs only if it contains no squarefree integer).

## Transport and residual phase tests

Write n=d m² with d squarefree, and n_0=d_0 m_0² for the first active index. After dividing by the first saddle, the field is
```
1 + Σ_(n active,n>n_0) V_n a_n exp(−w Δ_n),
Δ_n = sqrt(2π/q)(m sqrt(d)−m_0 sqrt(d_0)).
```
Here the V_n are jointly independent uniform phases after division, a_n>0, and p_n=a_n exp(−rΔ_n) has sum one and log p_n=−αsqrt(n)+O(log(2n)). Independence follows even after dividing by the common first phase by conditioning on it. All implied constants can depend on the fixed twist.

Use the [angular-deficit and perturbation estimates](https://github.com/eliottcassidy2000/math/commit/d96c6e53aeb3824b1876527db4e6c03620aab2da): a zero within δ of r implies Σ p_n|Q_n+1|²=O(δ) at its height, where Q_n=V_n exp(−itΔ_n). Conversely at the edge a deficit O(γδ), for sufficiently small fixed γ, gives a zero with real displacement O(γδ). The latter follows by Taylor/Rouché: the value at r+it has real part half the deficit, imaginary part at most its square root, and the derivative is within O(sqrt(deficit)) of the positive constant Σp_nΔ_n.

For every represented squarefree d≠d_0, put m_d=h_(d mod q), n_d=d m_d². For the exceptional class d_0 fix one further active n_1=d_0 m_1², e.g. m_1=m_0+q. For a nonpivot n=d m² with d≠d_0, there is an exact frequency relation
```
(m_1−m_0)m_d Δ_n − (m_1−m_0)m Δ_(n_d)
                      − m_d(m−m_d)m_0 Δ_(n_1) = 0.
```
Thus the corresponding quotient of phase powers is independent of height. Condition on the pivots and V_(n_1); the residual test phases are independent Haar, because the still independent numerator V_n is raised to a nonzero integer power. The exponents are O_q,b(sqrt(n)); also p_(n_d) ≫ p_n, from n_d≤n, the common n^(-3/4) amplitude and the finite set of nonzero Fourier magnitudes. The fixed anchor p_(n_1)>0 obeys the same lower comparison with p_n. It follows from the deficit criterion that each invariant belongs to one fixed arc of length O_q,b(sqrt(n) sqrt(δ/p_n)), capped by the circle length. Under n≤(L/α)² its log probability is at most −(L−αsqrt(n))_+/2+O(log L). Ignore class d_0 in the upper bound: its O(L) indices have total log cost at most O(L²).

For the lower bound truncate at N=((L+10 log L)/α)², enlarging the fixed 10 if needed. The omitted p-radius is o(δ). Prescribe angle zero for sqrt(d_0) times the height parameter and, for each pivot n_d, prescribe a value of sqrt(d) times that parameter making its rotated phase exactly −1. The multiplication map by m_d on the circle is onto, so each target exists regardless of m_d. Distinct squarefree radicals are Q-linearly independent, and the continuous one-parameter height orbit approximates all these finitely many angles simultaneously. Independently require each nonpivot, including the exceptional class, to be within a fixed small multiple of min(1,sqrt(δ/(N p_n))) of −1 at those targets. Given the pivots, their log costs are at least −(L−αsqrt(n))_+/2−O(log L) each. One actual height approximates the required finite angles closely enough, and the omitted tail has controlled radius. Thus the perturbation test yields the claimed zero with room to spare. In the time mixture further restrict x to an interval of length comparable to δ at 1; this costs only O(L) in logarithm.

## Counting the free pivots

In each residue s, Möbius inversion for squarefree integers gives
```
#{d≤U: d squarefree and d≡s mod q} = κ_s U + O_q(sqrt(U)).
```
For the main term, the congruence k²j≡s mod q contributes gcd(k²,q)/q when its gcd divides s, and zero otherwise. The absolutely convergent series summed against μ(k)/k² factors into exactly the local expression for κ_s displayed above. The errors from integer endpoints and the tail k>sqrt(U) are O_q(sqrt(U)). The pivot n_d=d h_s² then has density κ_s/h_s². Consequently the nonpivot active counting function is (ρ_A−ρ_P)U+O_q(sqrt(U)). Partial summation of the ramp (L−αsqrt(n))_+ contributes (ρ_A−ρ_P)L³/(3α²)+O_q,b(L²). The phase costs give the extra 1/2 and finish the proof.

## Same number of residues, different savings

At q=12 take A={1,2,10,11} or A'={1,4,8,11}. Both supports are real-symmetric and both can have minimal period 12. Each has ρ_A=1/3. The sums of local factors divided by h_s² (omitting the shared factor Π_(p∤12)(1−p^(-2))/12) are respectively 4 and 3. Since that Euler product is 9/π², the ratio of the all-height cost to the per-unit cost is 1−9/π² in the first case and 1−27/(4π²) in the second. In the second case the residues 2,5,7,10 have h_s=2: their squarefree indices are dark but their first square multiples are usable pivots.

```python
from fractions import Fraction as F
q = 12
def pivot_total(active):
    total = F(0)
    for s in range(q):
        h = next((m for m in range(1,q+1) if s*m*m%q in active), None)
        if h is not None and s%4:
            total += (F(2,3) if s%3==0 else F(1))/h**2
    return total
assert pivot_total({1,2,10,11}) == 4
assert pivot_total({1,4,8,11}) == 3
```
