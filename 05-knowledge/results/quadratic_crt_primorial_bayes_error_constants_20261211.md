# Exact primorial prefactors for the two quadratic CRT tests

Continue [the shared quadratic row decoder](https://github.com/eliottcassidy2000/math/commit/06e458d6a58b0eb6ee075877fec38864ec7e8b25), with P_b the law of b−U² at b=0,1, P their fair mixture, and Q the product of the one-prime mixtures. Take the odd primorial q_Y=product of odd p≤Y, k=ω(q_Y), and let χ(p)=(-1|p). For a fair prior the optimal row-decoding error E has the sharp equivalent
```
E(q_Y) ~ 2^(−k)/(2π).
```
For testing the common bit against independent prime-by-prime bits, the overlap A=1−TV(P,Q) instead satisfies
```
A(q_Y) ~ C (3/4)^k (log Y)^(1/3),
C = (e^γ/2)^(1/3) product_(p>2) [(1+1/(3p))(1−1/p)^(1/3)].
```
The testing error with equal priors is A/2. The logarithmic factor comes from one of the two row supports dominating after conditioning, not from a change in the exponential base.

## Row decoding at a critical likelihood balance

Write S_b for the support of P_b locally or globally, as indicated. At each odd prime the regular common residues give total row-0 mass 2n_p/p, with n_p=(p−4−χ(p))/4. At y=0, always common, the two probabilities are 1/p and 2/p. At y=1, common only for χ=1, they are 2/p and 1/p. Thus the row-0 probability of the local common support is
```
u₀,p = (1+χ(p)/p)/2.
```
Conditional on row 0 and the full common support, the base-two log likelihood ratio S=log₂(P₁/P₀) is a sum of independent variables: +1 with probability 1/(p u₀,p), −1 with probability 2·1_(χ(p)=1)/(p u₀,p), and zero otherwise. Their means are −χ(p)/(p u₀,p), so the summed mean is bounded by convergence of the character prime sum. The variance is 4 log log Y+O(1), and the sum of third centered absolute moments is O(log log Y), by [Mertens in the fixed modulo-four classes](https://people.math.carleton.ca/~williams/papers/pdf/057.pdf). Berry–Esseen now gives probability 1/2+O(1/sqrt(log log Y)) that S≥0, and probability O(1/sqrt(log log Y)) for any specified integer S. Hence the finite likelihood smoothing satisfies
```
E[min(1,2^S) | row 0, common support] = 1/2 + O(1/sqrt(log log Y));
```
the negative S part costs that same order by a geometric sum. The fair decoding error is half of this expectation times the product of u₀,p. The product of (1+χ(p)/p) tends to L(1,χ) product_(p>2)(1−p^−2)=(π/4)(8/π²)=2/π, giving the stated constant. More generally for prior probabilities π₀,π₁ with log₂(π₁/π₀)/(2 sqrt(log log Y))→z finite, the error divided by π₀ product(u₀,p) tends to Φ(z): move the threshold in the same calculation. This distinguishes actual likelihood selection from treating every common residue as a tie.

## Common bit versus independent bits

The row-1 probability of the local common support is u₁,p=(1+1/p)/2, since at the endpoint y=0 it always assigns 2/p. Consequently Q(S_b)=product_p (1+u_(1−b),p)/2. The product for b=0 is (3/4)^k product_p (1+1/(3p)); for b=1 it has χ(p) in place of 1. The former has the stated logarithmic growth with constant C by ordinary Mertens and an absolutely convergent correction, while the latter is O((3/4)^k). Since P vanishes outside the union, this gives A≤(1+o(1))Q(S₀).

For the matching lower bound, under Q conditioned on S₀ the prime coordinates are independent. At p, with probability (1−u₀,p)/(1+u₁,p)=1/3+O(1/p) the read is exclusive to row 0 and the density ratio P₀,p/Q_p contributes a factor 2. A regular common read contributes 1; a singular common read contributes at least 2/3 and occurs with probability O(1/p). With conditional probability tending to one the exclusive count is at least k/4 (variance O(k)), while the singular count is o(k), by Markov since its mean is O(log log Y). Thus P/Q≥(1/2)P₀/Q>1 with probability 1−o(1) on S₀. On that event min(P,Q)=Q, proving the equivalent.

The calculation is for the exact squarefree primorial model. The [relative two-row transfer](https://github.com/eliottcassidy2000/math/commit/06e458d6a58b0eb6ee075877fec38864ec7e8b25) gives the same equivalents for actual corrected echo rows if q_Y divides H+1, q_Y is little-o of both available row lengths, and row proportions tend to one half: all probabilities and local marginals are then uniformly relatively accurate, with k copies accumulating at most O(k[q_Y/min K_b+|π₀−1/2|]) log relative error for the independent-product comparison. For the testing prefactor require that error tend to zero; for the row decoder it is enough that q_Y=o(min K_b) and π₀→1/2.

A finite exact convolution uses the integer weights 2n_p,1,2·1_(χ=1) at likelihood increments 0,+1,−1. At Y=997 and k=167 it gives E/product(u₀,p)≈0.427044644, consistent with slow convergence on the log-log variance scale. No numerical fitting is used for the constants.
