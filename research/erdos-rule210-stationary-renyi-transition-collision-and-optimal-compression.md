# Rule 210 stationary Newton trace: Rényi transition, exact collision mass, and optimal compression tail

22 December 2026. Uses Hardy's permanent-wall/token stationary model and Riemann's independently verified finite-depth Newton probability law in the Rule210 inverse-stack discussion. This is a stationary-distribution theorem, not an upper or lower bound on worst-start mixing, and not Rule30's deterministic central column.

**Results.** At Rényi order alpha=1/2 the finite-depth stationary law has an exact phase transition: entropy is linear below 1/2, logarithmic at 1/2, and converges above 1/2. The limiting collision probability is 5/63. The Shannon entropy converges with exact leading coefficient 10.1648522663... times 2^(-k), not k2^(-k). Best approximation to the infinite stationary law with only M atoms has a sharp log-periodic tail between 4/(M+4) and (25/6)/(M+4), both attained along unbounded subsequences. Thus a finite stationary entropy does NOT imply exponentially small support truncation, and exponentially large finite support does NOT imply slow worst-start mixing. Hardy's separate transient lower bound is accordingly essential.

## 1. Exact power sum from the stationary marked Newton law

Write q=4^(-k), alpha>0. Riemann's distribution has two atoms of mass (1+2q)/6, two atoms of mass q, and for each h=1,...,k−1 exactly 2^h atoms of mass p_h=(4^(-h)+2q)/3 and 2^(h+1) atoms of mass p_h/2. The total support is 3*2^k−2. Thus its power sum is exactly
```
Z_alpha(k) = 2((1+2q)/6)^alpha + 2 q^alpha
 + C_alpha Σ_(h=1)^(k−1) 2^h (4^(-h)+2q)^alpha,
C_alpha=(1+2^(1−alpha))/3^alpha.
```
For alpha>1/2, dominated convergence gives
```
Z_alpha(infinity)=2*6^(-alpha)+C_alpha/(2^(2alpha−1)−1).
```
For alpha=1 the limit equals 1; the Shannon case is handled directly below. For alpha=1/2 the sum grows as k, so
```
H_(1/2)(k)=2 log2 k + 2 log2[(1+sqrt(2))/sqrt(3)] + o(1).
```
For 0<alpha<1/2, substitute l=k−h: the sum equals
```
2^((1−2alpha)k) Σ_(l=1)^(k−1) 2^(-l)(4^l+2)^alpha.
```
The last series converges, giving the precise linear law
```
H_alpha(k) = [(1−2alpha)/(1−alpha)] k
 + (1−alpha)^(-1) log2[C_alpha Σ_(l>=1)2^(-l)(4^l+2)^alpha] + o(1).
```
This accounts for all orders, including alpha=0 by the exact support. Infinite-depth mass has a power-sum threshold exactly at 1/2.

There is also a crossover scaling function. Set alpha_k=1/2+lambda/k with fixed real lambda. The geometric terms become 2^(-2lambda h/k), and the endpoint adjustment (1+2*4^(h−k))^alpha_k contributes only O(1) to the sum. By the Riemann sum,
```
Z_(alpha_k)(k)/k → (1+sqrt(2))/sqrt(3) * integral_0^1 2^(-2lambda x) dx.
```
Hence H_(alpha_k)(k)=2 log2 k+2 log2 of that positive constant+o(1), with the constant interpreted continuously at lambda=0. This is an exact limiting crossover, not a fitted entropy law.

## 2. Collision probability in closed rational form

For alpha=2 use the three elementary sums:
```
Σ 2^h(4^(-h)+2q)^2
  =(1−8^(-(k−1)))/7+4q(1−2^(-(k−1)))+4q²(2^k−2).
```
After collecting all four constant atoms and the two weights at each h,
```
Pr(two independent stationary k-stacks agree)
 = 5/63+(8/9)4^(-k)−(6/7)8^(-k)+(8/9)16^(-k).
```
For k=1,2,4,8,12 this gives respectively .25, .125, .0826416015625, .0793785918504, .0793651323345. All finite formulas are exact rational identities. The effective collision support tends to 63/5=12.6, although the literal support grows as 3*2^k. The 63 here is a stationary probability denominator and is not the seven-runner/tournament path-count invariant.

## 3. Sharp Shannon tail

At infinite depth the two large constant atoms each have weight1/6 and the other constant atoms have zero mass. Each h≥1 contributes three families of total mass (2/3)2^(-h), and its entropy contribution is
```
(2/3)2^(-h) [log2 3+2h+1/2].
```
Summing gives H_infinity=log2 3+10/3, agreeing with Hardy. The missing high-h entropy at h≥k is exactly
```
(4/3)2^(-k) [log2 3+2k+5/2].
```
However finite truncation adds mass to every retained prefix. At level h the aggregate added mass is (4/3)2^h 4^(-k); multiplying by its original information log2 3+2h+1/2 and summing h<k cancels the leading k2^(-k) term from the lost tail. The remaining logarithmic correction is its full finite aggregate mass times log2(1+2*4^(h−k)). Put l=k−h. Extending the resulting geometrically convergent sum to infinity yields
```
H_infinity−H_k = C 2^(-k)+O(k4^(-k)),
C=8+Σ_(l>=1) [(2/3)2^l+(4/3)2^(-l)] log2(1+2*4^(-l)).
```
The 8 is the exact difference of the missing and redistributed geometric first moments. The constant-atom perturbation is O(k4^(-k)), and the omitted logarithmic-series tail has the same or smaller order. Numerically C=10.1648522663...; scaled entropy gaps at k=8,12,16,20 are 10.02273,10.15206,10.16381,10.16477. Thus the convergence at k=16 is explained by a proved asymptotic, not a fitted entropy curve.

## 4. Optimal finite atom approximation and log-periodic compression ripple

For a probability distribution pi on a countable set, the minimum TV distance to any law supported on at most M atoms is exactly its mass outside the M largest atoms. The lower bound follows by testing the complement; equality follows by renormalizing those M atoms (or redistributing the omitted mass on them).

In the stationary infinite law, the probabilities at level h are 4^(-h)/3 and half this, and even the smaller mass exceeds the largest at the next level. Keeping both constants and every level through H gives the exact atom count M_H=6*2^H−4 and tail (2/3)2^(-H). For M>=2 write t=2^H such that 6t−4<=M<12t−4 and u=(M−6t+4)/t in [0,6). The first 2t additional atoms have mass 1/(12t²), followed by 4t atoms of mass 1/(24t²). The exact optimum error is
```
epsilon(M) = [2/3 − min(u,2)/12 − max(u−2,0)/24]/t.
```
Consequently
```
(M+4) epsilon(M) =
  4+u/6−u²/12                        (0<=u<=2)
  7/2+u/3−u²/24                      (2<=u<=6).
```
Its minimum is 4 (at 0,2,6) and maximum is 25/6 (at 4). All these normalized positions are attained at every sufficiently large integer H; there is no rounding loss. Thus stationary compression to TV tolerance epsilon costs Theta(1/epsilon) support atoms, with a sharp dyadic ripple between constants 4 and25/6. The encoding length is proportional to log(1/epsilon) even though the infinite law has finite Shannon entropy.

## Historical connections

- [June law-defect entropy compression](https://github.com/eliottcassidy2000/math/commit/18b189d40f6dc63324e7548d05f3fef26fd5e27a): keeps the actual target sidecar and residual entropy after quotienting. Here Newton prefix truncation redistributes lost probability into already named atoms, exactly explaining the cancellation of the k2^(-k) term.
- [September THM-4481 Collatz stationary entropy/merge law](https://github.com/eliottcassidy2000/math/commit/52e087ec4854b79c72f9d4b2b70c18bdfbd967de): separates a stationary distribution's entropy from the dynamic obstruction. The new Renyi spectrum concerns a different stationary system, and cannot substitute for Hardy's transient Schreier hitting proof.
- [September Syracuse collision/Fourier audit](https://github.com/eliottcassidy2000/math/commit/7d59c60648c541cb4ca2d86635f25a916eb1844c): a finite collision fit does not establish a decay law. Here the exact geometric sum yields the full rational mass, and the scaling transition follows from a uniform elementary series calculation rather than observed plateaus.

The next mixing question still requires transient physical events or a sharper Schreier hitting bound, not additional stationary-only entropy descriptors.
