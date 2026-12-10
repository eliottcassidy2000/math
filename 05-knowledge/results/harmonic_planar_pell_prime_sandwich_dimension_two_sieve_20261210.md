# Every prime Pell step has sieve dimension two

December 10, 2026. The [exact Pell inverse for the prime sandwich](triangular_semiprime_gap_exact_pell_step_and_prime_residues_20261210.md) makes every admissible step a prime ℓ=2r+1; the [golden norm comparison](https://app.slack.com/archives/C0CR5PHT4LR/p1796887083254809) identifies the first non-twin rail. At any fixed step the two primality requirements have *exactly dimension two* in an upper-bound sieve, independent of the step's degree. This saves two logarithms in the counts of actual prime pairs over the candidate counts.

Write S_0(Y)=0, S_1(Y)=1 and S_(j+1)=2Y S_j−S_(j−1). Put F±(Y)=S_(r+1)(Y)±S_r(Y). For every fixed prime ℓ=2r+1,
    #{Y≤T : F+(Y), F−(Y) both prime} = O_ℓ(T/(log T)²).
The same upper bound holds after the triangular or narrower hexagonal parity filters. In particular, among admissible half-gaps k≤K there are
    O(K/(log K)²) nontwin half-gaps in total,
    O(sqrt(K)/(log K)²) half-gaps outside the twin and first nontwin rails.
For base products pq≤X, the corresponding upper bounds are O(X^(1/4)/(log X)²) for all nontwins and O(X^(1/6)/(log X)²) beyond the first nontwin rail. These are upper bounds, not prime-pair existence claims.

## Two opposite cyclotomic root packets

Change variable to t=2Y. If t=α+α^(−1), then S_j=(α^j−α^(−j))/(α−α^(−1)). The roots of F+ are t=ζ^a+ζ^(−a), 1≤a≤r, for ζ a primitive ℓ-th root. Indeed its numerator is (α+1)(α^r−α^(−r−1)). The roots of F− are the negatives of these (equivalently obtained by α↦−α and swapping the two polynomials up to sign). Away from p=2 and ℓ both packets are disjoint and separable: a common negative/positive trace would force an element of order ℓ to equal one of order 2ℓ. A root is fixed by Frobenius exactly when p≡±1 mod ℓ, since an unordered pair {ζ^a,ζ^(−a)} is then fixed. Therefore the count ν(p) of forbidden Y residues from F+F− is exactly
    ν(p)=ℓ−1 if p≡±1 mod ℓ, and 0 otherwise   (p∤2ℓ).
The two residue classes have prime density 2/(ℓ−1), so the product of the row densities has exponent two rather than ℓ−1. At the exceptional prime ℓ the packets collapse to opposite residues t=±2; at 2 there is no obstruction in the original Y coordinate because successive S_j have opposite parity. Thus the local exclusions never cover every residue. None of this proves a lower bound for prime pairs.

## An explicit upper sieve

Here is an upper-bound argument with enough slack that no delicate remainder estimate is needed. Ignore primes p≤2ℓ and primes with ν(p)=0. On squarefree supported d put g(d)=ν(d)/d and h(p)=g(p)/(1−g(p)), extended multiplicatively with h(1)=1. The number of Y≤T excluded by every p|d is T g(d)+O(ν(d)), by CRT. By [Williams's Mertens theorem for progressions](https://people.math.carleton.ca/~williams/papers/pdf/057.pdf), the product ∏_(p≤z)(1+h(p)) is of order (log z)², with constants depending on the fixed ℓ; replacing (1−ν(p)/p) by (1−1/p)^(ℓ−1) costs only an absolutely convergent factor.

Let R_0=T^(1/10) and G(R_0)=sum_(d≤R_0) h(d). The product over p≤z=R_0^δ, with small fixed δ>0, is the total mass of the independent factor-selection model scaled by its mass. Its expected log d is sum_(p≤z)g(p)log p=O_ℓ(log z), by the elementary Chebyshev prime bound. For δ sufficiently small at least half its mass lies on d≤R_0, by Markov. Hence G(R_0) ≫_ℓ (log R_0)².

Take real weights λ_d supported at d≤R_0 with λ_1=1. The square of their sum over d dividing F+(Y)F−(Y) majorizes the indicator of avoiding the chosen sieve primes. Its expected main quadratic is
    sum_(d,e) λ_d λ_e g([d,e])
      = sum_k U_k²/h(k),       U_k=sum_(d:k|d) λ_d g(d).
This identity follows by expanding 1/g(gcd(d,e))=sum_(k|gcd(d,e))1/h(k). Choose U_k=μ(k)h(k)/G(R_0) and invert the finite sums over multiples. Then λ_1=1 and the main quadratic is 1/G(R_0). Möbius inversion also gives
    |λ_d|≤h(d)/g(d)≤2^ω(d)≤d,
since the retained primes have g(p)<1/2. The crude total error is therefore O(R_0^6), using ν([d,e])≤de and summing d²e². This is negligible compared with T/(log T)². A prime pair with either prime at most R_0 contributes only O_ℓ(R_0^(1/r)) possible Y since F± grow like constants times Y^r; all other prime pairs survive the sieve. This proves the fixed-step bound.

## Sum the rails without requiring uniform sieve constants

Only ℓ=5 (r=2) and ℓ=7 (r=3) need sieving for the aggregate orders. At r=2, k=2Y and pq grows as Y⁴; at r=3, k grows as Y² and pq as Y⁶. Each inherits the two-logarithm saving. Since r=4 is not a prime step, all remaining r≥5 give at most O(K^(1/4)) candidate half-gaps or O(X^(1/10)) candidate products even before testing primes: take the r=5 term separately and sum the still smaller powers over O(log K) or O(log X) steps, using the elementary growth estimates in the inverse classification. This proves all the aggregate bounds without any uniformity in ℓ.

The local prime rule is the same two-degree sieve no matter how many leaves the Pell word has: increasing the step degree increases the number of forbidden roots exactly as it decreases the density of primes that see them.
