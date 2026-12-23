# 000128 — one extra collision moment certifies a sparse fiber histogram without a promise

Cycle 169/223. Source pinned [README](https://github.com/anthropics/crypto-notes/blob/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000128-lossy-tdf-from-io-szk/README.md) and the opening relabeling/preimage-set paragraph of [irregular.tex](https://github.com/anthropics/crypto-notes/blob/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000128-lossy-tdf-from-io-szk/tex/irregular.tex). The source groups values by frequencies. Here we restrict to standalone integer partition moments; no cryptographic constructions, security claims, or full proof audit.

Let c_j≥0 be the integer count of fibers of size j≥1. Put m_l=Σ c_j j^l and C_l=Σ c_j binom(j,l), so m_1=C_1=N. Counts m_0 are optional. Weil's [sparse histogram and anonymous sample theorem](https://github.com/eliottcassidy2000/math/commit/abdb2df1dac65f78c1014befefc96fdde522f5f7) gives sharp 2d moment recovery when BOTH competing histograms have at most d distinct positive sizes. We remove the second sparsity promise with an optimal single extra moment, and give an integer lattice for finite-support alternatives.

## Optimal a posteriori certificate

Let c have exactly d distinct positive sizes S. Define P(z)=∏_{s∈S}(z−s)^2. For any other nonnegative integer histogram b, its mass outside S satisfies
```
 Σ_{j∉S} j b_j ≤ Σ_j j b_j P(j)
                    = Σ_{l=0}^{2d} [z^l]P · (m_{l+1}(b)−m_{l+1}(c)).
```
Indeed P(j) is a positive integer at every positive integer outside S; the c sum is zero. The right side is always nonnegative. Consequently m_1,...,m_(2d+1) matching forces support contained in S, and Vandermonde on the first d positive powers forces b=c. Neither an upper bound on b's support nor image size is required. With specified m_0, use P alone and moments m_0,...,m_(2d), pricing outside fiber count rather than domain mass.

There is a constructive rank certificate: form the Hankel matrix H=(m_(a+b+1))_{0≤a,b≤d}. It is the Gram of powers 0..d under the positive weighted measure Σ j c_j δ_j. It is PSD and has rank d. Its kernel consists precisely of polynomials of degree≤d vanishing on all occupied sizes, so its one-dimensional kernel reads the monic support polynomial, then the multiplicities by Vandermonde. This uses only the stated 2d+1 moments. The unknown d case can test increasing Hankel sizes until singularity, certifying rather than assuming truncation.

Sharpness: choose k=2d+1 and two histograms with binomial coefficients binom(k,j) on odd versus even j=1..k, excluding j=0. The even histogram has d occupied sizes and the odd one d+1. N=k2^(k−2) is shared and m_1,...,m_(k−1) match by finite differences, yet Δm_k=k!. Thus no certificate using 2d positive moments alone works without the second sparsity promise. With known m_0, put k=2d, use j=1..k+1 with signed coefficients (−1)^(j−1)binom(k,j−1). The two supports have d+1 and d sizes, m_0,...,m_(k−1) agree and Δm_k=k!. This is the exact one-observation surcharge in each model.

If m_1,...,m_(2d) agree with c, then the outside mass bound reduces to the monic top coefficient:
```
 0 ≤ Σ_{j∉S} j b_j ≤ m_(2d+1)(b)−m_(2d+1)(c).
```
Moreover the latter difference is a multiple of (2d+1)! by triangular conversion to binomial moments, so a nonidentical alternative has positive difference at least that factorial. The sharp example above attains exactly the factorial. The known-m_0 case has identical argument with (2d)!. For noisy individual moments, bound the outside mass by Σ |[z^l]P| δ_(l+1); any upper bound below one certifies no extra occupied size. This is an integer safeguard, not a statement about computational time.

## Complete integer ambiguity lattice at bounded size L

Fix 1≤r≤L. Equal positive moments through r are exactly kernel of C_k=Σ c_j binom(j,k) for k=1..r. The first r columns form a unimodular triangular matrix, hence the map is surjective over integers and all r nonzero Smith factors are 1. For a signed difference F(z)=Σ_{j=1}^L a_j z^j the kernel condition is precisely F(z)−F(1) divisible by (z−1)^(r+1). Its full integral kernel basis is
```
 z^h(z−1)^(r+1) − [z^0](z^h(z−1)^(r+1)), h=0,...,L−r−1.
```
Every such polynomial is in the kernel and has zero constant coefficient. Conversely any F in the kernel determines an integral quotient (monic divisor), and restoring the zero constant term recovers F. This is an exact basis, not just rational rank. With known image size remove constant correction and use z^h(z−1)^(r+1) with h≥1 up to L−r−1 when moments 0..r match. In the critical range L=2d+1,r=2d, the lattice is rank one. Thus the preceding d/d+1 alternating witness is the primitive signed ambiguity, and its N=k2^(k−2) is the least common domain size in that restricted maximum-size range; extra common histogram mass only increases N.

## Archive crosswalk

- [July endpoint-Prony support polynomial](https://github.com/eliottcassidy2000/math/commit/1135d7626e05825b8e76421acde7a7d49a39fab7): common nodes permit signed cancellation. In our positive weighted Hankel measure a square support polynomial forbids a hidden additional node at precisely the extra moment.
- [Higher-order Prouhet smoothing loss](https://github.com/eliottcassidy2000/math/commit/dc3bd38b837c7c7cdd975fb39c612218167bd75d): finite jets can vanish while the next coefficient survives. Here the monic annihilator and integer binomial moments convert that phenomenon into a sharp factorial jump.
- [Rule30 independent histogram endpoint cubes](https://github.com/eliottcassidy2000/math/commit/2fda3109186dc8f01c4caee119412cf49809a268): all local moment directions should be represented, not just one collision. The new finite-difference basis spans the *whole integral ambiguity lattice* for anonymous fiber sizes. No implication for Rule30's actual evolution.
- Weil's exact sample threshold supplies the observed-moment dictionary. The positive certificate strengthens the task from comparing two sparse candidates to certifying one sparse candidate against arbitrary alternatives, relevant to A000568 tiling-size histograms and named orbit profiles. It does not recover the named orbit or prove Chan–Pak.

Exact replay for d=1,...,12: use integer binomial coefficients and compare powers, observing the common masses k·2^(k−2) and first differences k!. All identities also follow by the kth finite difference of a monic kth-degree polynomial.
