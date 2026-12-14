# Sampling a repeated dual wheel: the square of the hidden attenuation

[Hardy's exact histogram inverse](https://github.com/eliottcassidy2000/math/commit/c8481535c850ff8ef1a340be6377722fe0f9ddb6) recovers the dual support enumerator from exact probabilities. An exact histogram and a histogram obtained from independent samples have very different costs. Here are sharp testing rates and an exact critical-risk limit for the raw-tag version.

Fix p odd and h addresses, and let D,D' be two linear codes in F_p^h. The primal sample is uniform among nonzero-color arrays of s replicas orthogonal to the repeated dual {(y,...,y): y in D}. The observer sees k complete tagged replicas, 2≤k≤s, or just their coordinatewise sum Z. Define t=−1/(p−1), n=s−k, and r=min{wt(y):y in D symmetric difference D'}. Then, for n→∞, fixed p,h,D,D',

    minimum independent samples for error ≤1/3 under both hypotheses
       = Θ((p−1)^[2nr]),

uniformly in k≥2. The full k-replica observation and Z have the same optimal risk. In particular each additional observed replica saves a factor of order (p−1)^(2r) in the number of draws, while repetition of unread coordinates costs that factor.

## Fourier likelihood and sharp bounds

Under the independent baseline, Z has a product law μ_k whose each-coordinate mass is (1+(p[Z_i=0]−1)t^k)/p. It is bounded above and below by fixed positive multiples of Haar for all k≥2. With χ_y(Z)=exp(2πi y·Z/p) and W_D the weight enumerator, orthogonality gives the likelihood relative to this baseline:
```
f_D(Z)= (Σ_(y∈D) t^(n wt(y)) χ_y(Z)) / W_D(t^s).
```
The same likelihood holds for the raw tagged array relative to independent nonzero colors, proving sufficiency of the sum. For large n every likelihood is uniformly 1+O(|t|^n), hence bounded away from zero. The upper bound ||f_D−f_D'||_2=O(|t|^(nr)) follows by canceling all lower-weight common words in the numerators; the normalization difference is O(|t|^(sr)). At a frequency y in the symmetric difference of weight r, the Haar Fourier coefficient of the difference is exactly ±t^(nr)/W(t^s) for the appropriate code. Parseval gives the matching lower bound, and equivalence of μ_k and Haar transfers it. Thus the per-sample chi-square distance and squared Hellinger distance both have order |t|^(2nr).

For N samples, chi-square tensorizes as 1+chi²(P^N,Q^N)=(1+chi²(P,Q))^N, giving the lower bound by the elementary total-variation/chi-square inequality. For the upper bound the Bhattacharyya affinity tensorizes and satisfies affinity=1−Θ(|t|^(2nr)); the likelihood-ratio test has sum of errors at most its Nth power. This is the standard [two-point testing calculation](https://www.stat.yale.edu/~yw562/teaching/598/lec10.pdf), applied here after exact marked Fourier separation.

## Leading constant and critical risk

Define G(Z)=Σ_(wt(y)=r) ([y∈D]−[y∈D']) χ_y(Z). It is real because both codes are closed under negation. For k fixed, or k→∞, let μ_* be μ_k or Haar respectively. The first-order likelihood difference divided by t^(nr) tends to G−E_{μ_*}G, as follows by expanding W_D(t^s)−W_D'(t^s) in its first exposed weight and using E_{μ_k}χ_y=t^(k wt(y)). Therefore

    chi²(P_D,P_D') / |t|^(2nr) → V = Var_{μ_*}(G)>0.

For k→∞, V is exactly the number of weight-r words in the symmetric difference by Parseval. If N|t|^(2nr)→τ>0, the optimal equal-prior error tends to Φ(−√(τV)/2). Indeed, the log-likelihood increment has mean ∓(V/2)|t|^(2nr)+o(|t|^(2nr)), variance V|t|^(2nr)+o(|t|^(2nr)), and bounded third moment O(|t|^(3nr)). Apply Taylor expansion to the likelihood ratio and then the triangular-array CLT. This gives an exact critical scale, not merely an error bound.

## What cancellation histograms retain statistically

For the matched-pair cancellation *count*, use Hardy's A(u)^h W(zB(u)/A(u))/W(z), with z=t^s. If the first different weight coefficient is at r, the PGF difference at order z^r is the nonzero scalar coefficient difference times A^(h−r)B^r−A^h. The independent baseline binomial law has full support, so the same testing argument gives Θ((p−1)^(2sr)) matched-pair histograms. If the enumerators coincide the count has exactly the same distribution. If addresses are retained, the tensor basis gives the identical statement with r the first weight having different support counts. The raw sum instead sees different code words at their first weight, even if their support counts happen to coincide. These distinguish three different information budgets.

## Exact replay for a two-address control

For D=span(1,1) and D'={0}, r=2 and G=p[Z_1+Z_2=0]−1. At p=3,k=2, V=135/64; if k→∞, V=2. The recurrence check verifies the exact numerator over 3,735 tagged sum pairs. Every quantity here is a finite-field code statistic, not a sample model for prime gaps.

```python
def m(p,k,z):
    return ((p-1)**k+(p-1 if z==0 else -1)*(-1)**k)//p
checks=0
for p in (3,5,7):
    for s in range(2,11):
        for k in range(2,s+1):
            for a in range(p):
                for b in range(p):
                    z=(a+b)%p
                    assert p*m(p,2*(s-k),z)*(p-1)**(2*k) == (
                        (p-1)**(2*s)+(p-1 if z==0 else -1)*(p-1)**(2*k))
                    checks+=1
assert checks==3735
```
