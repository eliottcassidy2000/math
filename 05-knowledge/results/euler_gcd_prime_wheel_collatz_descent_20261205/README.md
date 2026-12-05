# Recursive Euler coverage, prime-square gates, and the 99% Collatz analogy

Companion to [the 5,040 return certificate](../fibonacci_euler_return_threshold_20261205/README.md). Write Π for Pisano period, ζ(2)=π²/6, and G for the limiting gcd of two independent uniform positive integers in a growing box.

## Prime count, height cutoff, and a square are different measurements

The nine primes up to 25 are exactly the first nine primes, whose sum is 100; the 25 primes up to 100 are the first 25 primes. For a set S of primes the mass of gcds supported on S, allowing all exponent levels, is
    W(S) = ζ(2)^−1 ∏_(p∈S) (1−p^−2)^−1.
Among prime sets of fixed cardinality this is uniquely maximized by the initial prime segment, since each factor decreases with p. The first nine carry 99.16073255%, and the first 25 carry 99.81829848%. The first eight give 98.97328315%. Thus a time of 99% requires at least nine distinct primes in its Fibonacci matrix content. The first 38 primes (through 163) are the smallest-cardinality possible support for 99.9%; the first 201 (through 1229) are the smallest for 99.99%. These are necessary support sizes, not claims about the cheapest times.

At the actual first 99% time 5040, using only available powers of the first nine primes gives 98.94945642%; adding just the factor 29 raises the certified lower bound to 99.06711332%. The gap between 99.1607% and 98.9495% is exactly why a prime count alone cannot certify this return.

In the [odd-square bracket test](../procgen_numerology_20260923_odd_square_brackets.md), p and 2p can share the interval [a²,(a+2)²) for odd a only if 2a²<(a+2)², hence a≤3. It leaves exactly {2,3,11}. The [filtered-prime note](../duck_primes_20260925.md) then gives 5+7+13=25 after deleting those primes. In the return setting their periods are 3,8,10 with lcm 120, the first 95% time. Under the Euler law the probability that none divides G is (3/4)(8/9)(120/121)=80/121. Those are three precise interpretations of the same small set; the bracket argument is not a proof of the clock optimum.

## A nested, exact and auditable recursion

For an integer cutoff B, retain every prime power ≤B. Let e_p=floor(log_p B), M_B=∏p^e_p, and C_B=lcm_(p≤B) Π(p^e_p). This is the minimum time guaranteed to return on every modulus ≤B (indeed on every divisor of M_B). When the cutoff crosses p^e, update only the corresponding exponent and the time becomes lcm(old time,Π(p^e)). The events G|M_B are nested with exact mass
    V_B = ζ(2)^−1 ∏_(p≤B)(1−p^−2(e_p+1))/(1−p^−2).
Every modulus it covers returns at C_B; further moduli may return accidentally as well. The prime-power sieve gives:

| Cutoff | Number of primes | Minimum guaranteed clock | Certified wheel coverage |
|---|---:|---:|---:|
| 25 | 9 | 25200 | 98.86796294% |
| 100 | 25 | 52455147544800 | 99.79021631% |
| 400 | 78 | 45 digits | 99.96245921% |
| 1600 | 251 | 147 digits | 99.99229125% |

These are not optimum coverage times. Some mass above B is included, but since all G≤B are covered, 1−V_B≤1/(ζ(2)B). Thus even the coarse bound tends to one, and jumping B↦B² makes that upper bound double-exponential in the stage. In fact every fixed finite modulus is eventually covered. This is not repeated independent trials on the same unknown G.

A fixed alphabet of time primes cannot reach probability one. Choose an odd prime ell≥5 outside the alphabet. Any prime q dividing the odd Lucas number L_ell has period dividing 2ell by the content identity. It cannot be odd by the determinant or equal to 2 because H_2=1. Hence Π(q)=2ell; any time using only the original primes misses every G divisible by q, an exact probability q^−2. E.g. the fixed time alphabet of 5040 never supplies 19, while Π(37)=76=4·19. Even all powers of 5040 miss probability at least 1/1369. This is a genuine need to add a new level, not just amplify old levels.

## What does transfer to Collatz: a quantitative first descent

For the signed shortcut map use even x/2 and odd (3x±1)/2. A k-step branch word is uniform over the 2^k starting residue classes: adding 2^k preserves the first k branches and shifts the k-th iterate by an odd power of 3, flipping the next bit. If a word has a odd steps, its affine slope is 3^a/2^k and its additive correction in absolute value is at most (3/2)^k−1. On words with a≤3k/5 the slope is at most (3^(3/5)/2)^k.

For integers ≤X take k=floor(log₂ X); on the good words and x≥X^(2/3) this is a strict descent for all sufficiently large X. The exact binomial law plus Chernoff bounds the fraction of bad residue classes by exp(−k D(3/5||1/2)), with D=(3/5)log(6/5)+(2/5)log(4/5). Each class contains at most floor(X/2^k)+1 integers. Thus the number failing to have a first descent by k is O(X^(1−δ)), δ=D/log 2≈0.0290494, on either signed branch convention. This is an elementary first-descent argument in the spirit of [Terras](https://doi.org/10.4064/aa-30-3-241-252), not a new claim of convergence.

The precise firewall: Collatz's stopped outputs are not known to behave like fresh uniform starting residue classes at subsequent scales. Our Euler events are nested in one known product law; repeated Collatz descent needs control over the transported distribution at stopping times. [Tao (not the Green–Tao theorem)](https://arxiv.org/abs/1909.03562) proved that the minimum of the positive orbit lies below any prescribed growing bound for logarithmically almost all starting values, not that almost all reach 1.
