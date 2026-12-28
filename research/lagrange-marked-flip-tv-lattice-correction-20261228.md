# The first lattice correction in marked flip total variation

Let P_k be the triangle-increment distribution of a uniformly sampled oriented marked class, with k unmarked sites, and let p_k(r)=4^(−k) binom(2k,k+r). Set h=floor(sqrt((k+1)/2))+1 and δ_k=h−1/2−sqrt(k/2). Then, writing φ for the standard normal density,

    TV(P_k,p_k) = 2 φ(1) k² 4^(−k) [1 − (47/12 + 2δ_k²)/k + O(k^(−3/2))].

The lattice contribution is quadratic in the displacement of the *midpoint*, not linear in the displacement of the integer cutoff. The result does not apply after the twin fold or simple quotient.

## Tail reduction

Use the [marked Burnside expansion](https://github.com/eliottcassidy2000/each-problem/commit/e60c31c75fbc8ecb45345dddeddb1ff5f4911a29). Let q_k be the increment law in the single core 3-cycle term, whose relative weight is a=2 binom(k,3)4^(−k). The law difference is a(q_k−p_k) plus total-variation error O(k⁶16^(−k)). It is enough to find the sign of q_k−p_k, not the sign of the much smaller remaining terms.

For μ=(2+z+z^(-1))/4 the triple-weight factor equals μ(4μ−3)², so q_k−p_k=15p_k−24p_(k−1)+9p_(k−2). Divide by p_k and multiply by the positive denominator k(k−1)(2k−1)(2k−3); direct binomial ratios give a positive constant times
    12r⁴+(8k²−56k+36)r²−k(k−1)(4k−15).
The unique nonnegative crossing in r² is k/2+3/4+O(k^(-1)); hence q_k−p_k is positive exactly for |r|≥h on its support, for all sufficiently large k. With s=k−2 and centered second difference Δ, q_k−p_k=(3/2)Δp_s+(15/16)Δ²p_s. Summing the two tails telescopes:
    TV(q_k,p_k)=3[p_s(h−1)−p_s(h)] + (15/8)[Δp_s(h−1)−Δp_s(h)].

## Midpoint and Edgeworth contributions

Put σ=sqrt(s/2), w=(h−1/2)/σ, and H_j for the probabilists' Hermite polynomials. Stirling at bounded x=r/σ gives the local expansion
    p_s(r)=σ^(−1)φ(x)[1−H_4(x)/(24s)]+O(s^(−5/2)).
The midpoint difference is therefore
    p_s(h−1)−p_s(h)
      = −σ^(−2)φ'(w)
        + σ^(−2)(φ H_4)'(w)/(24s)
        −σ^(−4)φ'''(w)/24 + O(k^(−5/2)).
The Δp_s difference in turn is −σ^(−4)φ'''(w)+O(k^(−5/2)). In the first expression, w=1+sqrt(2/k)δ_k+O(k^(−1)) and the derivative of −φ'(w)=wφ(w) vanishes at 1. Thus the midpoint displacement enters only through −2δ_k²/k relative to the leading term. Also (φ H_4)'(1)=−6φ(1) and φ'''(1)=2φ(1). Substitution gives
    p_s(h−1)−p_s(h)=2φ(1)/k [1+(19/12−2δ_k²)/k]+O(k^(−5/2));
    Δp_s(h−1)−Δp_s(h)=−8φ(1)/k²+O(k^(−5/2)).
The 19/12 consists of +2 from s=k−2, −1/4 from the local Edgeworth term, and −1/6 from the centered difference. The second-difference summand then contributes −5/2 to the relative coefficient, yielding −11/12−2δ_k² for q_k versus p_k. Finally a=(k³/3)4^(−k)(1−3/k+O(k^(−2))) supplies the remaining −3. This is the next term of the [leading marked law](https://github.com/eliottcassidy2000/math/commit/56af6c6d92e075f5175e22e1b55e500fe022555d).

Numerical spot checks of the exact telescoped expression at k=100,300,1000,3000,10000,30000 reproduce the bounded rounding fluctuations; no fit is used in the proof.

## The correction across orders

When k is sampled uniformly from 1 through K, the phase δ_k is asymptotically uniform on [−1/2,1/2], with interval discrepancy O(K^(−1/2)). Indeed, on a complete shell j≤sqrt(k/2)<j+1, restricting the fractional part to [a,b) means counting integers in [2(j+a)²,2(j+b)²); this gives 4j(b−a)+O(1), compared with 4j+O(1) in the whole shell. Summing over j and discarding the incomplete last shell costs O(sqrt K) integers. Replacing floor(sqrt(k/2))+1 by h differs only at k=2j²−1, again O(sqrt K) exceptions.

In the normalization TV/[φ(1)4^(−k)] = 2k²−C_k k, the limiting distribution of C_k is 47/6+U² with U uniform on [0,1]. In particular the limiting range of subsequential coefficients is [47/6,53/6], the average coefficient is 49/6, and the limiting CDF at 47/6+x is sqrt(x) for 0≤x≤1. This phase distribution is over tournament orders, not random arc endpoints.
