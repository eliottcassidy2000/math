# Prime-power Jordan blocks have an exact two-corner height law

2026-12-12. This evaluates [Erdős's integral cross-block formula](erdos_wild_jordan_integral_smith_height_20261212.md) when both block lengths are powers of the coefficient prime, and gives the *entire* Smith profile at and just below the height transition. It concerns the marked matrix model, not all tournament palettes or absolute shtukas.

Let p be any prime; let the block lengths be r=p^a≤s=p^b. Let the separation Δ have valuation t≥1 in Z_p. The largest Smith valuation of the cross block is exactly

    max(st, (r+s−1)t−b).

Once b≥(r−1)t there are r nonzero Smith factors of the compressed r-generator module, all at valuation st. At b=(r−1)t−1, there are exactly k factors of valuation st−1, k of valuation st+1, and r−2k of valuation st, where k=2 if p=2,t=1,r≥4 and k=1 otherwise. The original rs-dimensional operator also has rs−r unit factors. Thus one parameter step before the flat profile, a single pair breaks away at all odd primes, but two pairs can break away in the binary depth-one case.

## Evaluate the height

For completeness the cross-block operator is multiplication by Δ−x−y on Z_p[x,y]/(x^r,y^s). Its inverse over Q_p has coefficients binom(i+j,i)/Δ^(i+j+1), and each occurs by applying the inverse to 1. The denominator height is therefore the largest of (i+j+1)t−v_p binom(i+j,i), for 0≤i<r, 0≤j<s. Compressing by y=Δ−x gives Z_p[x]/(x^r,(Δ−x)^s), whose presentation determinant has valuation rst.

For i+j≤s−1, the height is at most st, reached at (0,s−1). In the remaining region put x=r−1−i, y=s−1−j, and d=x+y≤r−2. Let σ be base-p digit sum. Since i+j=s+(r−2−d), complementing inside the a-digit all-(p−1) word gives

    v_p binom(i+j,i) = b + [σ(d+1)−1−σ(x)−σ(y)]/(p−1).

Subtract the value at the upper corner (r−1,s−1). The change is at most −td+d/(p−1), since σ(d+1)≥1 and σ(x)≤x, σ(y)≤y. This is nonpositive and gives the second candidate exactly. The case r=1 has only the first region.

## Smith profile through the transition

When b≥(r−1)t the maximum is st; the compressed presentation has r factors and their sum is rst, so they are all st. To go one step below, work in the basis 1,x,…,x^(r−1) in the compressed presentation. The Toeplitz coefficients are binom(s,j)(−1)^j Δ^(s−j), of valuation (s−j)t+b−v_p(j) for 1≤j<r, and st at j=0. The identity v_p binom(p^b,j)=b−v_p(j) follows since binom(p^b−1,j−1) is a unit by the base-p digit criterion.

At b=(r−1)t−1, the smallest entry valuation is st−1. Its coefficients are exactly those j with j t+v_p(j)=(r−1)t. If j<r−1, write d=r−1−j. Since j and r have a common factor p^v where v=v_p(j), r−j=d+1≥p^v, so v≤d. Equality dt=v with positive d occurs only for p=2,t=1,d=1,v=1; this gives j=r−2 if r≥4. Otherwise only j=r−1 attains the minimum. After division by p^(st−1), reducing the Toeplitz matrix mod p, its rank is r minus the index of the first nonzero coefficient (the remaining factor is a unit in F_p[x]/x^r). This gives k=1 or 2 for the minimum factors. The height law gives maximum st+1 and the average is st, so exactly k factors must lie at the maximum as well.

**Checks.** Direct factorial-valuation maximization across 325 choices of p∈{2,3,5,7}, prime-power lengths and t≤5 agreed with the height formula. Examples at the one-step transition: p=2,r=s=4,t=1 yields (3,3,5,5); p=3,r=s=3,t=1 yields (2,3,4). A tall rectangular example r=2,s=16,p=2,t=1 has height 16, not the corner's value 13. This is why the all-ones lower diagonal can be the decisive read.
