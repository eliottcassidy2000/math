# A truncated logarithm hides the prime channel from any finite Bombieri moment bank

The [triangle-deficit reformulation](https://github.com/eliottcassidy2000/math/blob/1e2e3bf3b7b3b9ea83ad8c81896149a23b87e1da/research/dirichlet-grh-unlabelled-optimal-triangle-defect-tower.md) asks for the twin-prime main term. The [two-channel composite balance](https://github.com/eliottcassidy2000/math/blob/42a4752f78abac9129c02de696a0cc1457420b43/research/littlewood-hardy-littlewood-deficit-composite-second-third-balance.md) shows why the first two nontrivial [Bombieri moments](https://matwbn.icm.edu.pl/ksiazki/aa/aa28/aa2828.pdf) leave a prime-sensitive direction. Adding an arbitrary but finite number of these tests does not determine prime mass in the formal normalized factor model, even if the observer is also told the total mass. This is not an arithmetic counterexample to Elliott–Halberstam or a claim about the unique moment vector of the actual primes.

## Factor profiles as generating polynomials

For squarefree n with m prime factors, give its factors normalized log sizes t_i>0 with sum 1. The k-th normalized generalized von Mangoldt coefficient Λ_k(n)/(log n)^k is the k-th derivative at z=0 of

    F_t(z) = ∏_i (exp(t_i z)−1).

This follows by expanding the product by subsets and applying the definition Λ_k = μ * log^k. The factors of log n not included in the normalization can instead go in the sampling mass. The first derivative is 1 for the one-part profile, 0 for all the rest. Thus reading that derivative is exactly the missing prime test.

Fix any K≥2. Put M=K+1 and x=exp(z/M). Take one profile for each m=1,…,M: m−1 parts of weight 1/M and the remaining part (M−m+1)/M. Its product polynomial is

    P_m(x) = (x−1)^(m−1) (x^(M−m+1)−1).

The P_m form a basis of the dimension-M space of degree ≤M polynomials vanishing at x=1, because their vanishing orders are the distinct integers 1,…,M. Each has coefficient 1 on x^M, so the coefficient of x^M in a signed profile mixture is precisely its total signed mass.

## Exact invisible direction

Let

    L_K(x) = M Σ_(j=1)^K (−1)^(j−1) (x−1)^j / j = Σ_m c_m P_m(x).

After x=exp(z/M), this is z+O(z^(K+1)). It therefore has first derivative 1 and derivatives 2,…,K all zero. Its degree is K<M, hence Σ c_m=0. Also c_1=1, since only P_1 contributes to the first derivative.

Split the coefficients into positive and negative parts and divide by their common positive total. This constructs two **probability measures** on valid normalized profiles, agreeing in every test of orders 2,…,K but disagreeing on their one-part mass. For K=2 the signed coefficients are (1,−9/4,5/4); for K=3 they are (1,−8/3,8/3,−1). The prime-mass differences after normalization are 4/9 and 3/11. The equality is exact for the model; equal log fractions are not being asserted for distinct actual primes.

The cutoff is sharp for this entire M-profile basis when total mass is known: if two mixtures have equal mass and equal tests at orders 2,…,M, their difference polynomial has degree at most M−1. Agreement of those derivatives forces its Taylor series at x=1 through degree M to be the Taylor series of c M log x for some c (substitute z=M log x). The coefficient of (x−1)^M is zero on the polynomial side and (−1)^(M−1)c on the logarithm side. Thus c=0, the difference polynomial is zero, and the basis makes the mixtures identical.

## Structural dictionary and next move

The coordinate change is a staircase/Pascal read: the factor-count basis has exact triangular leading terms (M−m+1)(x−1)^m, while logarithm/exponential conversion makes the target prime coordinate a hidden derivative. This parallels the named Pascal reserve problem: raw coordinate count does not help if the tested projection has an invisible direction. Here one explicit log truncation realizes it with positive mixtures on both sides.

The limitation is for the observation map on abstract profiles, not a proof of ambiguity at Bombieri's calibrated arithmetic values. A route to the triangle bound must use extra arithmetic (such as the composite signed balance), an estimate for a growing and quantitatively stable bank, or factor-profile constraints stronger than positivity and total mass. This construction does not provide any of those estimates.
