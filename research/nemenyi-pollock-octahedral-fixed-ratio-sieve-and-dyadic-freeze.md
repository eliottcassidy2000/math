# Octahedral fixed-ratio charts: dyadic freeze and quantitative sparsity

The [seven-distinct octahedral Pell family](https://github.com/eliottcassidy2000/math/blob/d311dc041e27bc05f63276c9fa127399558a13f4/research/nemenyi-pollock-octahedral-nonpaired-five-cube-pell.md) targets 5m³ with reserved indices m−1,m,m+1 and four remaining indices averaging m. Its FCC equation is

    6m(A²+B²+C²) + 6ABC = m(m²−19).

The dyadic gate and the fixed-ratio obstruction are different: the first forbids following the Vieta moves **even where actual positive solutions exist**; the second bounds the set of roots reachable within any fixed finite collection of ratios, even before positivity.

## Every packet in the pinned chart is isolated under the three moves

The mod-four lock forces 4|m. Write s=v₂(m). The equation gives v₂(ABC)=s−1, because m²−19−6(A²+B²+C²) is odd. All of A,B,C are nonzero. The product of any two has valuation at most s−1, but an integral Vieta move on the FCC sheet needs that product divisible by 2m. Thus not one of the three moves is integral at any packet in this chart. This is a 2-adic counterpart to the [ternary freeze on pinned tetrahedral cubes](https://github.com/eliottcassidy2000/math/blob/c7e264c99c9ba7529ffa33a6326b8acda98ceabd/research/hardy-pollock-pinned-cubes-ternary-register-no-vieta.md), with a different lost prime mark.

## A fixed ratio reaches at most O(X/√log X) roots

Fix C/m=a/b in lowest terms with b>0. For positive indices, |C|<2m by complementary pair sums, so ratios of magnitude at least two can be discarded. The equation for A,B is equivalent to

    3[(2bA+aB)² + (4b²−a²)B²] = 2[(b²−6a²)m²−19b²].

The binary form is positive definite. If B₀=b²−6a²≤0 there is no solution. Otherwise put D₀=4b²−a²>0. At an odd prime outside 6bB₀D₀·19 for which −D₀ is nonsquare, the valuation of the form on the left is even: strip the largest common power of p from the two coordinates and the remaining form is a unit. The polynomial B₀m²−19b² has two simple roots exactly when 19B₀ is square mod p. Thus the blocking primes have the character conditions

    χ_{−D₀}(p)=−1,   χ_{19B₀}(p)=+1.

The negative and positive discriminant characters are distinct, since they take different values at −1. If the positive character is nontrivial, the conditions select one quarter of the reduced residue classes for a common modulus. If it is trivial they select one half. In particular their reciprocal-prime sum is δ log log z+O_{a,b}(1), with δ=1/4 or 1/2, respectively, by Mertens in fixed arithmetic progressions. This parallels the [fixed-ratio tetrahedral obstruction](https://github.com/eliottcassidy2000/math/blob/5a4e5eb033d9122e40ebb0a8c8206771b3167f5b/research/pollock-fixed-ratio-fcc-cubes-density-zero-local.md), but here the signs guarantee independence whenever the positive character is nontrivial.

For a blocking prime, exclude just valuation exactly one. The forbidden set is 2(p−1) residues modulo p², of density g(p)=2(p−1)/p². By CRT any squarefree intersection d has density g(d) and integer-interval remainder |r_d|≤∏_{p|d}2(p−1)≤2^ω(d)d. Use [Selberg's upper-bound sieve, Theorem 30](https://terrytao.wordpress.com/2015/01/21/254a-notes-4-some-sieve-theory/) with D=X^(1/4), R=√D, keeping blocking primes p≤z=R^c for a small absolute positive c. The error sum ∑_{d≤D} τ₃(d)|r_d| is O(D^(2+ε)). The denominator is J=∑_{d≤R}h(d), with h(p)=g(p)/(1−g(p)). To see J≥(1/2)∏_{p≤z}(1+h(p)), normalize this full product to a probability distribution on squarefree d. Prime inclusions are independent with probabilities g(p), so E log d=∑g(p)log p≪log z. Choose c so this is at most (log R)/2 and apply Markov. The product grows as (log z)^(2δ) by the reciprocal-prime estimate and g(p)=2/p+O(1/p²). This proves O_{a,b}(X/(log X)^(2δ)), in particular O_{a,b}(X/√log X), with the stronger log X denominator when the positive character is trivial. A fixed finite bank satisfies the same square-root-log upper bound; the estimate is not uniform in an expanding ratio bank.

For C/m=1/6 this recovers 13U²+11R²=120K²−19 with m=12K on the integer Pell subchart. The first blocking prime is 17, with K≡6,11 mod 17 giving its two roots. Among K modulo 17² exactly 32 classes have valuation one and are already rejected. Allowing all odd valuations rejects 1/9 of K in natural density at this prime alone. For instance K=6 has 120·6²−19=17·253 and fails that ratio, without implying anything about other seven-term representations.

These estimates leave the ratio variable and the centered-index restrictions as important missing parts of a general Pollock proof; the upper bound does not give an asymptotic, a lower density, or a nonrepresentation outside the named chart.
