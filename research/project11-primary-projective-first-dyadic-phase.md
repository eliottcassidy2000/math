# The sharp projective cancellation clock reaches the first dyadic phase

[Euler's sharp-density construction](https://github.com/eliottcassidy2000/math/blob/0e919eb5b9ed1a76c58b4cc48e40cf30830752c1/research/euler-project11-primary-projective-clock-sharp-density.md) handles phase s≥2. The same companion reaches **every** phase s≥1 at every prime, including p=2,s=1. The only potential extra binomial term is real as a matrix, but it is zero in the particular deepest named coordinate.

Let C be the companion of X^r−1−p^s X^(r−1), r≥2. As in the preceding result, C mod p is the cyclic permutation P and the projective order of C mod p^s is r (the lower powers move the coordinate lines). Write B=C^(r−1). The exact identity C^r=I+p^sB holds. Define the marked read λ(U)=(U e_r)_(r−1). Since λ(I)=0 and λ(B) mod p is 1, to get the sharp return law it suffices to prove
```
v_p(λ((I+p^sB)^m)) = s+v_p(m)     for m≥1.
```

For j≥2 the j-th binomial term has relative valuation at least (j−1)s−v_p(j), using j binom(m,j)=m binom(m−1,j−1). This is at least one except possibly j=2 in the first dyadic phase. In that exception B² mod 2 is P^(2r−2). Its image of e_r is *not* e_(r−1), since r does not divide (2r−2)−(r−1)=r−1. Hence λ(B²)=0 mod 2, supplying the missing digit. The linear term therefore fixes the valuation in every case. A direct companion replay over p=2,3,5, ranks 2–9, phases 1–4 and returns 1–200 checks all 19,200 valuations up to the available four extra digits.

For Q=s+e(r−2), the deepest coordinate is the one requiring precision Q in the [projective-clock criterion](https://github.com/eliottcassidy2000/math/blob/0f173b8fe8029bd46290e6604407fa0e0be47e87/research/project11-primary-cancellation-projective-return-clock.md). Thus any maximal loss has n+1=rm with p^(Q−s) dividing m. The converse follows because that divisibility kills all non-scalar terms modulo p^Q. In particular maximal loss occurs on exactly one class mod r p^(Q−s), and the projective order there is exactly r p^(Q−s).

## Why a first-order nonscalarity test cannot replace the mark

For a general first dyadic return U=I+2B and an off-diagonal marked functional λ, the normalized leading coefficient for odd m is λ(B) mod 2. For even m, dividing λ(U^m) by 2^(1+v₂(m)) yields λ(B)+λ(B²) mod 2. The quadratic expression can therefore cancel an individually nonzero linear read. Equivalently the even branch starts from U²=I+4(B+B²). The cyclic companion works because the quadratic direction lands at another site, not because the quadratic term vanishes as an operator. This supplies a marked diagnostic at the exceptional phase, not a Witt or geometric interpretation.
