# Neutral guards lose only logarithmically many bits

For fixed r≥0 and length L divisible by 2^(r+1), the number N_r(L) of ±1 words with zero binomial moments through degree r satisfies

    c_r 2^L / L^( (7/2)·2^r − r − 3 )  ≤  N_r(L)  ≤  C 2^L / sqrt(L).

Thus the entropy loss from exact neutrality is **Θ_r(log L)**, improving the O(sqrt(L)) guarantee of [sparse reserved repairs](https://github.com/eliottcassidy2000/math/blob/f5ad5ee2c94e5af525c7f954d540e0c2eb580932/research/fermat-gilbreath-neutral-guards-full-entropy-sparse-reserve.md). The polynomial power in the lower bound need not be optimal. This counts words on a contiguous guard with no outside slot forbidden and no additional quotas; it is not a prime result.

The base r=0 is exactly the central binomial coefficient. At the next step put L=2n. Take two r−1-neutral length-n words u,v with equal degree-r binomial moment. Concatenate (u,−v). Translation of v by n does not change its degree-r binomial moment because all lower moments vanish; in lower degrees both halves still vanish separately. The concatenation is therefore r-neutral. Different ordered pairs give different words.

The integer degree-r moment of an n-word has absolute value ≤binom(n,r+1), hence at most 2·binom(n,r+1)+1 possibilities. Cauchy–Schwarz yields
    
    N_r(2n) ≥ N_(r−1)(n)^2 / (2·binom(n,r+1)+1).
    
Writing the polynomial loss as n^E gives E_0=1/2, E_r=2E_(r−1)+r+1, so E_r=(7/2)·2^r−r−3. Every r-neutral word is already balanced at degree zero, giving the upper bound. Unlike the [24-slot finite guards](https://github.com/eliottcassidy2000/math/blob/d8e9ce426328962aea61b4a8d4c8f7b85a3044c6/research/gilbreath-octic-onset-24-slot-guards-large-multiplicity.md), this argument does not need a short-block census; unlike the primitive correction bank it does not prescribe arbitrary bits in advance. It simply makes the final two half-guards agree on one additional scalar before gluing them.
