# Compulsory divisibility sharpens the rarity bound for actual hub starts

This combines the [mandatory-endpoint sieve](https://github.com/eliottcassidy2000/math/blob/496fb7a636b839005cf97b48edc18abd4fd89586/research/littlewood-gilbreath-dilated-hub-growing-depth-prime-rarity.md) with the [compulsory dilation product](https://github.com/eliottcassidy2000/math/blob/c0446809c23abca05578602d5808747b2b9efdc0/research/weil-gilbreath-hub-sharp-exponential-dilation.md). Treat the latter as **divisibility**, not just a minimum size. It shrinks the number of small candidate dilations before the sieve.

Let N_r(X) count starting primes of actual consecutive-prime runs below X containing r full cap-291 hub returns after any common positive integer dilation. Put z=(log X)/4, R=60060r, K=143r+1, Λ=log(log z/log R). Let F_r be the product of the primes >13 that individually reject every undilated r-return word. Let κ=29.33976973604… be the known rate log F_r=(κ+o(1))r. Uniformly for log log X ≤ r ≤ (log X)^α₀, for any fixed α₀<1, the bound is

    N_r(X) ≤ O(log X) + O(X exp(−B_r + o(r))),
    B_r = max(log F_r, (KΛ + log F_r)/2).

In particular for r=floor((log X)^α), fixed 0<α<1, the fraction of starts is bounded by

    exp(−(max(κ,(κ+143 log(1/α))/2) − o(1)) (log X)^α).

The transition occurs at α=exp(−κ/143)≈0.814506. Below it the combined bound is strictly stronger in its linear exponent than either the gap budget or the mandatory-offset sieve with an unrestricted dilation union.

## Proof

Starts at or below z account for O(log X). For any higher start, each compulsory prime must divide the common dilation d: otherwise multiplication by d permutes its residue field and a mandatory compositeness survives for one of the marked endpoints. Every relevant compulsory prime is ≤180r+1<z, hence cannot itself equal those endpoints. It follows that d is a multiple of F_r, not just d≥F_r.

Above the length R, the K mandatory offsets are distinct mod p for every p>R not dividing d. CRT up to z bounds the number of starts at a *fixed* d by

    2X exp(−K Σ_(R<p≤z,p∤d) 1/p).

The primorial modulus is at most X^(1/2) for large X, as in the original sieve. Set Y=exp((KΛ+log F_r)/2) in the case KΛ≥log F_r. For d≤Y, the sum discarded due to p|d is o(1), uniformly in the stated range. Indeed, with Z=max(R,log Y), the primes in (R,Z] contribute at most log(log Z/log R)+O(1/log R)=o(1), by reciprocal-prime summation. The divisors above Z contribute at most log Y/(Z log Z)≤1/log Z=o(1). Here log Y=O(r(1+Λ)), so log Z−log R=O(log(2+Λ)); uniformly at r≥log log X this is o(log R). The non-discarded sum is consequently Λ+o(1).

The number of d≤Y in the union is at most Y/F_r. Thus the small-d contribution is at most 2X exp(−KΛ+log Y−log F_r+o(r)) = 2X exp(−B_r+o(r)). For d>Y every counted start spends a distinct consecutive-prime gap of length at least Y; these gaps have total length at most X. This contributes at most X/Y. In the other case KΛ<log F_r, apply the same gap argument directly at d≥F_r, obtaining X/F_r with no union. Neither part assumes a bound for the largest individual prime gap.

For r=floor((log X)^α), Λ=log(1/α)+o(1). Dividing by π(X) costs exp(o(r)); the small-start term is negligible on this scale. This proves the asserted fraction and transition.

## Log-log depth keeps a second-order dilation term

Write L=log log X and take r=ceil(cL), fixed c>0. The same bound yields for the fraction of starting primes

    exp(−(143c/2)L log L + (143c/2)L log log L + (1−κc/2)L + o(L)).

This follows from Λ=log L−log log L+o(1), log F_r=κcL+o(L), and π(X)∼X/log X. It retains the contribution of the compulsory product at order L without changing the existing leading coefficient. These are upper bounds on counts of starts for one fixed dilated shape, not a maximum run length or a result on the prime-2 boundary.

## Upgrade: optimize how much of the tape to name

The [block-grouped endpoint sieve](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/gilbreath-hub-block-grouped-prime-start-sieve.md) can replace the mandatory-only per-return exponent. Put

    g₂(λ)=min(1,2e^(−5λ)),
    g₃(λ)=min(1,e^(−4λ)+e^(−9λ),3e^(−9λ)),
    C(λ)=143λ−2 log g₂(λ)−3 log g₃(λ).

A chosen binary digit supplies 5 additional endpoints; a ternary digit supplies 9, and a best pair of ternary choices shares 4. So summing the product-partition cells costs at most exp(−λ−r C(λ)); the 3 ternary and 2 binary blocks are independent choices for this count. The optional endpoints are distinct between blocks after removing mandatory joints, as checked in the cited block replay. The uniform error from the removed prime divisors is still o(r) even with all 180r+1 endpoints kept. Apply the same small-d union over multiples of F_r and choose log Y=(r C(Λ)+log F_r)/2 if r C(Λ)≥log F_r. Otherwise use the least dilation alone. The stronger exponent is

    B_r = max(log F_r, (r C(Λ)+log F_r)/2).

For r=(log X)^α the exponent per return is max(κ,(κ+C(log(1/α)))/2). The actual crossover is in the fully split regime and occurs at α=exp(−(κ+log 108)/180)≈0.827777. For r=ceil(c L), L=log log X, the resulting start fraction is at most

    exp(−90c L log L +90c L log log L +(1−c(κ−log 108)/2)L +o(L)).

This retains the improved leading 90c from keeping the optional endpoints, and quantifies the second-order gain from compulsory divisibility. Because every stage is an upper bound, neither crossover should be interpreted as an asymptotic for the true number of runs.
