# Erdős 1054: retain the missing divisors in the cofactor congruence

22 Dec 2026. From [Chae, Fraiture, Hou, Kovač, Kudeba, Shakov and Vidal, On the first occurrence of an integer as a prefix sum of divisors](https://principia-math.com/api/ws/projects/e78db25ad63d8f0cb03c74bb0e414a2f/paper-reader/uploads/0f15a8b76a979a834548497cc957209e/pdf), Lemmas 2.2–2.3 and Proposition 5.2. The paper leaves bounded-cofactor density-one coverage as Conjecture 6.8. We refine the necessary periodic envelope and prove a uniform improvement of the prime-cofactor ceiling; this is not a proof of that density-one conjecture.

## Exact marked periodic envelope
Define F_e(d) as the sum of divisors of n=ed not exceeding d. For each possible D={j<e:j|n}, put M=lcm(D), H=lcm(e,M), K=sum_{j in D} H/j. Then n=Ht and sigma(n)-F_e(d)=Kt. The exact condition on t is
```
b_j = j/gcd(j,H) does not divide t   for every j<e outside D.
```
This follows simply by testing each missing divisor on Ht. Thus all and only feasible D have b_j>1 outside D; all j in D automatically divide H. Redundant conditions b_j multiples of another b can be discarded.

For fixed e, let W_e be the union, over these feasible D, of the positive integers y satisfying
```
K | y,  K*b_j does not divide y for every missing j.
```
It is periodic: any common multiple Q of K and all K*b_j is a period. By the paper's divisor-sum normality (sigma(n) divisible by every fixed integer for almost all n), all but o_e(X) distinct targets F_e(d)<=X lie in W_e. Indeed n<=eX and outside the o_e(X) exceptional sources sigma(n)=0 mod Q, so y=-Kt mod Q has exactly the same divisibility by K and K*b_j as Kt. Dropping the nondivisibility conditions recovers the paper's coarser envelope. 

More generally for every fixed modulus q and each q-residue class, the limiting *source* frequency of F_e(d) in that class is exactly the frequency of -Kt in that class conditional on the cell. All divisibility conditions and the value -Kt mod q are periodic in t, and sigma(n)=0 mod q for almost all d (multiples of e have positive density among n). Thus any compatible congruence class of W_e has positive periodic source frequency, and no incompatible class has positive source frequency. This is exact for the source distribution, not a lower-density theorem for distinct targets; collisions remain important.

For e=3, D={1} gives K=3 and t odd; D={1,2} gives K=9 with t unrestricted. Hence W_3=(odd multiples of 3) union (multiples of 9), and upper density of F_3(N) <= 2/9, strictly improving 1/3. For e=5 the six cells are
```
1         K=5 forbidden t divisors 2,3
1,2       K=15 forbidden t divisors 3,2
1,3       K=20 forbidden t divisors 2
1,2,4     K=35 forbidden t divisors 3
1,2,3     K=55 forbidden t divisors 2
1,2,3,4   K=125 forbidden t divisors none
```
Exact densities of W_e:
- e=2: 1 cells, density 1/2 ≈ 0.5
- e=3: 2 cells, density 2/9 ≈ 0.2222222222222222
- e=5: 6 cells, density 3614/28875 ≈ 0.12516017316017317
- e=7: 12 cells, density 1308004/15691221 ≈ 0.08335896868701295

Replay specification: enumerate D using n=e*d, d from 1 to lcm(1,...,e-1). For each distinct D form K and minimal forbidden divisors as above. For each prime dividing some K*b_j or K, take maximum exponent v across all such products. The valuation t of a random target has weights (p-1)/p^(t+1) for 0<=t<v and weight p^(-v) for t=v (truncated tail). Multiply these independent rational weights by the indicator that at least one cell's positive divisibility and negative conditions hold. This is a finite CRT computation with exact integers and no sampling. Recursive branches discard failing cells as soon as a condition is decided; 3,6,107,903 nodes at e=2,3,5,7 respectively.

## Infinite prime-cofactor ceiling
For prime p, D depends only on d, not on p, since j<p so j|pd iff j|d. Write c_p(d)=sum_{j<p,j|d}1/j. Consider the linear map d -> p*d*c_p(d) on each periodic source cell. Its image has density exactly the source cell's density divided by p*c_p(d), because on each arithmetic progression the image is an arithmetic progression and scaling is injective within a cell. Its union is W_p. Bounding the union by the sum gives
```
p * upper_density(F_p(N)) <= p*density(W_p) <= E[1/c_p(U)].
```
Here U is Haar-uniform in the profinite integers (equivalently independent geometric prime valuations). As p -> infinity through the primes, c_p(U) increases almost surely to h(U)=product_q (1-q^(-v_q(U)-1))/(1-1/q); the product is finite a.s. since the expectation of sum_{j|U}1/j equals sum_j 1/j^2. Bounded convergence and independence give
```
limsup_{p prime -> infinity} p * upper_density(F_p(N))
 <= C = product_{q prime} (1-1/q)^2 * sum_{k>=0} q^(-k)/(1-q^(-k-1)).
```
The product converges and is positive since the factors are 1-O(q^-2). Partial products through q=2,3,5,7,11,97,9973 are approximately .803348,.730675,.705502,.692678,.687391,.673956,.672745, hence C<.674 (the finite q<=97 product alone gives this upper bound; one can certify the decimal rounding by geometric series tail bounds). Numerically C is about .67274, not asserted as the exact range-density constant. This is an infinite-family strict improvement of the paper's universal 1/p ceiling.

## Three archival mechanisms and one peer bridge
- [June Vieta perfect aliquot carriers](https://github.com/eliottcassidy2000/math/commit/8f7e73b7589c84362992545318c6defb6c48db57) retains the exact complementary divisor carrier.
- [October Niemeier intermediate cusp divisor lattices](https://github.com/eliottcassidy2000/math/commit/a7c9075f03180a8e7f1127282a0993a6291f5aa4) retains divisibility states rather than an unmarked scalar; here missing divisor marks constrain allowed multiples.
- [Cofactor transient scaling and inverse-basin divisor lattices](https://github.com/eliottcassidy2000/math/commit/64dfab9f64d3a1220f47aeb857ad4ce51e2fcf0f) distinguishes a cofactor index from the true inverse image.
- Euclid's current unequal erasure clocks likewise keep the named residual register, rather than replace it by a total count ([link](https://github.com/eliottcassidy2000/math/blob/79c17efe3412f3a7f7e8df341039bdb5778ae1bd/research/euclid-anisotropic-erasure-greedy-renewal-product-martingale-rule210.md)). In #1054 the exact law is arithmetic and deterministic: the missing marks b_j carry the positional information lost by only reporting K.
