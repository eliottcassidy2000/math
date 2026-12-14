# Polynomial middle wheels: exact two-end rank up to degree thirteen

This extends the [cubic rank-81 wheel](https://github.com/eliottcassidy2000/math/blob/31668691a6149d2d6b73008177ffd20474c85ec7/research/gilbreath_cubic_middle_prime_wheel_rank81_20261214.md) and uses [Hadamard's multi-hole compatibility rank](https://github.com/eliottcassidy2000/math/blob/c0e56c33003abb2920230379314814fa94ed38ac/research/gilbreath_multi_hole_prime_gluing_rank_and_integral_stability_20261214.md). A finite-field polynomial can affect both endpoints jointly only at a short, explicitly classifiable list of places. All rank equalities here concern the complete **symbolic** endpoint alphabet, not actual prime occurrences.

## 1. A short prime-field hole bound and the only possible large clock

Let f have degree at most d≥1, and take the fixed middle offsets f(0),…,f(N−1). If a reduction mod p is not a permutation and its full-field output misses exactly h residues, then p−1≤dh. This is the prime-field form of the [Wan–Shiue–Chen value-set bound](https://doi.org/10.1090/S0002-9939-1993-1155603-2). Here one can prove the needed inequality directly. Compare the full output multiset with one copy of every field element. There are h missing elements and a multiset of h excess elements (counted with repeats). If dh<p−1, both the full f-output power sum and the uniform one vanish for exponents 1,…,h: the corresponding polynomials have degree <p−1, including constants. Thus the missing and excess lists have identical first h power sums, and Newton identities in F_p (h<p) give identical elementary symmetric polynomials. They cannot be the same multiset because their supports are disjoint. This proves the inequality, including reductions of smaller degree; if a reduction is constant and the ambient degree bound is at least one, the asserted bound is automatic.

With one movable label on each end, a prime supplies a genuinely joint test only if precisely two residues are missing from the middle. Thus at a nonpermutation prime p≤2d+1, regardless of N. At a permutation prime the first N consecutive parameters hit exactly min(N,p) residues, so the only remaining possible joint prime is p=N+2. Prime 2 cannot couple a nonempty middle, and primes with one hole impose only separate unary vetoes. Each two-hole clock has rank three; the complete CRT register takes their tensor product.

## 2. Exact maximum for long middle blocks, and explicit scales

For N≥2d+1, set S_d={odd primes p≤2d+1 at which some degree-≤d polynomial has exactly p−2 distinct output values}. The exact maximum symbolic rank is

    3^( |S_d| + 1[N+2 is prime] ).

Necessity follows from the upper bound and the fact that every small prime's full parameter field was already sampled. For sharpness choose one such local polynomial at each prime in S_d; use x at N+2 if prime; use the constant zero at every other prime up through N+2. Choose all integer coefficients by coefficientwise CRT, increasing the representatives by common multiples to make them positive and the leading coefficient nonzero. The middle offsets are then strictly increasing on nonnegative indices. At p=2 the imposed constant residue makes the local constraint a harmless separate unary veto. At all unlisted primes larger than N+2, cardinality alone prevents a veto. Thus fixed middle labels never already cover a field. Each two-hole prime has its full three-state alphabets at both ends. CRT chooses those categories independently per endpoint, with a common choice of allowable residues at unary sites; adjusting by CRT periods ensures the left label precedes the middle and the right label follows it. This constructs the complete formal compatibility matrix, with no claim that all marked windows are realized by consecutive primes.

Explicit witness polynomials realize every possible odd prime p≤2d+1 for all d=2,…,13. Lists are coefficients in increasing degree:
    
    p=3: (0)
    p=5: (0,0,1)
    p=7: (0,1,0,1)
    p=11: (0,1,0,0,0,1)
    p=13: (0,12,2,2,0,0,1)
    p=17: (0,8,8,16,15,9,5,0,1)
    p=19: (0,12,17,8,3,18,2,16,0,1)
    p=23: (0,21,4,17,9,8,3,21,0,6,0,1)

Their image sizes are p−2. The degree bounds are 0,2,3,5,6,8,9,11 in increasing prime order, so each set saturates the hole bound by the time that prime can appear. Therefore the maximum ranks, when N+2 is prime, are
    
    d:           2     3–4     5      6–7     8      9–10    11–13
    max rank:   27      81   243      729   2187      6561    19683.
    
When N+2 is composite, divide the indicated entry by three. In particular the quartic stays at the cubic limit, but degree five adds an 11-clock and degree six adds a 13-clock. Rank 81 is not a bound uniform in polynomial degree.

## 3. Any bounded number of movable labels

With caps a,b and H=a+b, a nonpermutation prime with an active joint rank direction must have h≤H and thus p≤dH+1. At permutation primes the only possible coupled clocks are p=N+h with 2≤h≤H. When N≥dH+1, the exact maximum rank is a product of independent local maxima: at small primes maximize Hadamard's local Boolean rank over the nonempty attainable full-field hole counts (including the rank-one constant option), and at each large candidate prime use the fixed h and its local rank. The same switch-to-linear coefficientwise CRT realizes each maximum simultaneously without a whole bank veto. This is a finite classification of the symbolic maximum in terms of full-field value sets, not an estimate for the density of admissible or realized prime starts.

[Replay of local templates and explicit CRT middle blocks](fermat_polynomial_middle_wheel_exact_rank_through_degree_thirteen_20261214_replay.mjs).
