# Counting optimal hidden commutator masks, including a Mersenne family

Start from [Gauss's classification](https://github.com/eliottcassidy2000/math/blob/496613fd55c8f0ebaf295d03c9dacbdffc02894e/research/gauss-odd-clock-all-binary-circulant-commutator-carriers.md): the optimal masks for odd clock length ℓ are the monic self-reciprocal divisors P of (X^ℓ−1)² of degree ℓ−1, placed in the centered window. The two antipode coefficients also appear in [Hadamard's concurrent count](https://github.com/eliottcassidy2000/math/blob/a94850c675d41c34e5b6cf54ebcdb1f9b1220da0/research/hadamard-odd-clock-optimal-shared-bit-mask-count.md). Here the orbit weights are read arithmetically, and the focus is the prime, Mersenne, and prime-power families. Count **distinct distance masks**, not the number of marked lifts of each mask, and not complete finite models.

For each divisor d>1 of ℓ set w_d=|⟨2,−1⟩| in (ℤ/d)×. The exact mask enumerator is
```
F_ℓ(Y)=∏_(d|ℓ,d>1) (1+Y^w_d+Y^(2w_d))^(φ(d)/w_d).
```
The numbers of optimal masks **with** and **without** the antipodal leg are respectively [Y^(ℓ−1)]F_ℓ and [Y^(ℓ−3)]F_ℓ.

Indeed the odd polynomial X^ℓ−1 is squarefree in characteristic two. On primitive d-th roots, Frobenius doubles the exponent and reciprocal sends it to its negative. Their joint orbits give precisely the reciprocal blocks of irreducible factors, and each orbit has size w_d (the action on unit exponents is free). For a divisor of the square we can select each entire block to exponent 0, 1, or 2, independently. The d=1 block is X+1 and is the only odd-degree block. Since ℓ−1 is even, its exponent must be 0 or 2. For a symmetric polynomial of even degree over F₂, evaluating at 1 reads its middle coefficient: the reflected coefficients cancel. This middle coefficient is the antipodal leg and is 1 precisely when X+1 is absent.

## Prime clocks

Let p be an odd prime and w=|⟨2,−1⟩| mod p, t=(p−1)/w. Then F_p=(1+Y^w+Y^(2w))^t. The with-antipode number is the central trinomial coefficient T_t=[U^t](1+U+U²)^t. Without the antipode one needs w|2; this happens only for p=3, where there is one such mask. For p>3 the optimum mask is **unique exactly when** ⟨2,−1⟩ is the entire unit group: T₁=1, and for t≥2 the distinct exponent choices include all ones and the two swaps of one 0 and one 2. Thus the authority of the all-long mask can discard all alternatives at some primes, but not in general.

## A large composite family with a closed count

Take ℓ=2^m−1 with m an odd prime. This does not require ℓ prime. For every nontrivial d|ℓ, doubling has order m (its order divides m and cannot be one). A subgroup of odd order cannot contain −1, so all w_d=2m. Consequently the same central trinomial count holds with t=(ℓ−1)/(2m), and every optimum includes the antipode. By symmetry and unimodality under convolution, 3^t/(2t+1)≤T_t≤3^t. Hence log T_t=t log 3+O(log t). For m=3,5,7 the mask counts are respectively 1, 7, and 3139. The large supply of tied masks here comes from equal-degree reciprocal blocks, not from changing lift choices.

## A contrasting prime-power family

For ℓ=p^k with p≥5 and 2 primitive modulo p^k, each w_(p^j)=(p−1)p^(j−1), with one block at each scale. The antipode cannot be absent since p−1 does not divide 2. Dividing the remaining target degree by p−1 produces the base-p repunit. Its only representation using digits 0,1,2 has all digits 1, so the mask is unique at every such rung. At ℓ=3^k the same argument applies with w_(3^j)=2·3^(j−1), since 2 is primitive modulo every 3^j by the binomial lifting of 4−1=3. The two possible targets after dividing by two are the ternary repunit and the repunit minus one. Their unique digit lists give exactly two masks, one of each antipodal status.

This gives a count by arithmetic block sizes and an exact test for a particular leg, rather than inferring the rotation or the full carrier from size alone. It makes no claim about minimal-order models matching all local word tests or about a finite-table halting encoding.
