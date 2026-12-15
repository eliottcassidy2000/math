# Joint Fermat offset tests halve the sieve exponent at each successive marked rung

Fix a positive integer r. Start at any Fermat rung j≥2, write M_i=2^(2^(j+i−1)) for i=0,…,r−1, and test the **same integer offset h** using all r polynomials f_i(h)=1+2 M_i h−h². In any interval of length H≥2, at most O_r(H^(1/2^r)) offsets pass the simultaneous square tests at all good primes up to C_r H^(1/2^r). This specializes to the [single-rung square-root fence](https://github.com/eliottcassidy2000/math/blob/39a7c750296f4a9d90939ec322e7b05169c389f9/research/fermat-offset-whole-square-larger-sieve-and-dyadic-phases.md) and is a quarter-power fence for two rungs. The constants depend on r, not the starting rung or interval. The theorem concerns simultaneous local tests of a *shared offset*; it does not bound offsets selected independently on different rungs or supply an additional orientation.

## Good-prime joint table

Exclude 2, primes dividing any F_i=M_i²+1, and primes dividing any M_i−M_k. The discriminant exclusion makes each quadratic separable. Also f_i−f_k=2(M_i−M_k)h, so away from the excluded primes a common root would be h=0, where all the f_i equal 1. This holds over the algebraic closure. Hence every nonempty subproduct is squarefree of degree at most 2r, and its quadratic character sum is O_r(√p) by [the Weil character sum bound, as stated by Cochrane and Pinner](https://math.ksu.edu/~cochrane/research/charsum.pdf#page=1). Expanding the product of the r factors (1+χ(f_i))/2 gives
```
ν_r(p)=p/2^r+O_r(√p).
```
At roots, the formal half-weight differs from the square-or-zero indicator; there are at most 2r such positions, which fits the error. If an allowed table is empty no candidate remains, so it may be assumed nonempty. For all large p, 1/ν_r(p)≥2^r/p−O_r(p^(−3/2)).

## The missed primes cost O_r(1), uniformly

Whenever a is a fixed odd positive integer and p divides 2^(a·2^v)+1, the 2-part of the order of 2 modulo p is exactly 2^(v+1). This is because the order divides a·2^(v+1) but not a·2^v. In particular p≡1 modulo 2^(v+1). Let q=2^(v+1). The increasing distinct prime divisors p_k are therefore at least 1+kq. There are O_a(2^v) of them, by taking logs of their product. Since log x/x is decreasing for x≥3,
```
Σ_(p|2^(a·2^v)+1) log p/p
    ≤ Σ_(1≤k≤C_a 2^v) log(1+kq)/(1+kq)
    ≪_a (v+1)²/2^v.
```
In particular this is summable over the starting rung coordinate v. This handles the F_i. For i<k, write M_k−M_i = M_i(2^(a·2^u)−1) with a=2^(k−i)−1 odd and u=j+i−1. The latter factor is
`(2^a−1) ∏_(v=0)^(u−1) (2^(a·2^v)+1)`.
The sum of reciprocal-log costs of its odd prime factors is O_a(1), independent of u. All such a depend only on the fixed length r. This handles discriminants and seams with a single uniform cost calculation.

## Sieve conclusion

Sum log p/ν_r(p) over the good primes p≤Q. Mertens' estimate and the summable errors give a lower bound 2^r log Q−O_r(1). Take Q=C_r H^(1/2^r) so this exceeds log H by at least 1. Then [Gallagher's pair-difference argument](https://matwbn.icm.edu.pl/ksiazki/aa/aa18/aa1819.pdf#page=1) gives K≤Σ_(p≤Q)log p≪Q. This is a finite-rung tensorization at the level of overlapping quadratic residue tables, proved by checking every subproduct rather than assuming statistical independence.

Three archive cues: [dyadic linked shifts](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/tate-thickness/sharp-dyadic-linked-shifts.md) keeps the identification of inputs when subtracting charts; the [periodic-cover modulus](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/periodic-cover-prime-power-clock-modulus.md) keeps the prime-power part of the clock rather than its total length; and the [two-ternary-read fold reset](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/two-ternary-reads-force-an-exact-fold-reset.md) identifies a genuine shared-input comparison, not two separately feasible outputs. None identifies these tests with topological Bott periodicity or with an orbit theorem for Collatz.
