# The all-wheel quarter-turn tape has an eighth-scale endpoint ceiling

The [quarter-turn tape](https://github.com/eliottcassidy2000/math/blob/5b1803623fa36ccbd940d18cb66483a469e6bf9c/research/gilbreath-quarter-turn-affine-endpoint-clock.md) is mask 113, heights (3990,7980), and drift 7980. Every finite prefix is admissible at each prime, and the cyclic depth-six Pascal parity mark persists. It has four equally spaced named phases with one discriminant. Interlacing those four phases and applying the [integer-center reflection argument](https://github.com/eliottcassidy2000/math/blob/4cbb4423bcae084dc0cc97f518bac11602d192fa/research/weil-gilbreath-quarter-clock-and-new-actual-endpoints.md) gives, under Dirichlet GRH,

$$
L\le (1/8+o(1))(\log A)^2
$$

complete blocks of actual prescribed prime endpoints, as the fixed tape's start A tends to infinity. This is not a lower bound, a consecutive-prime existence assertion, or a statement about arbitrary Gilbreath runs.

## The single backward value

At the four odd phases, the endpoint indexed in quarter-block time k≥0 is exactly

    P(k) = F_1(k/4) = A+3990+1995(k+1)(k+2).

The four residue classes of k mod 4 correspond respectively to phases 1,3,5,7. Thus L complete blocks require every P(k) for 0≤k<4L to be prime.

Fix a prime p≥5 with p not dividing 1995. For nonzero square discriminant there are two root residues. They sum to −3 mod p. If their least nonnegative representatives sum to 2p−3, they are precisely p−2 and p−1. This happens exactly when p divides A+3990, the value at either of the two backward indices −2,−1. That is the **only** backward value needing exclusion. Otherwise the roots sum to p−3, and being distinct they have a smaller root at most (p−5)/2. This modular first-index bound is sharp as A varies modulo p, by choosing the roots (p−5)/2 and (p−1)/2.

For every fixed ε>0, the smoothed quadratic-character bound in the cited reflection argument, using [Lamzouri–Li–Soundararajan equation (4.9)](https://arxiv.org/pdf/1309.3595#page=15), supplies positive splitting-prime weight below x=(1+ε)log² A, of order log² A. The modulus can include the fixed factors and the discriminant, so its logarithm is log A+O(1). The extra primes dividing A+3990 contribute at most log(A+3990) log x, smaller than the positive surplus. Hence a splitting prime outside the exceptional primes exists at that scale. Its earlier root is at most (p−5)/2 and gives a composite P(k)>p for large A. Divide the root index by four and send ε to zero. One must not enlarge the analytic modulus by the full factor A+3990: it is excluded by its prime weight, not built into the character.

Replay: for 57 primes 11≤p<300 not dividing 7980, the 4,034 nonexceptional distinct-root start residues all satisfy the reflection and first-root bound; all 57 exceptional start residues give exactly p−2,p−1; each tested prime attains the stated finite first-index bound on a nonexceptional residue. The loop is intentionally independent of primality testing for the growing endpoint values:

~~~python
from math import isqrt
count = bad = sharp = 0
for p in range(11,300,2):
    if 7980%p == 0 or any(p%d == 0 for d in range(2,isqrt(p)+1)):
        continue
    worst = -1
    for A in range(p):
        roots = [k for k in range(p) if (A+3990+1995*(k+1)*(k+2))%p == 0]
        if len(roots) != 2:
            continue
        if (A+3990)%p == 0:
            assert roots == [p-2,p-1]
            bad += 1
        else:
            assert sum(roots)==p-3 and roots[0] <= (p-5)//2
            worst = max(worst,roots[0])
            count += 1
    assert worst==(p-5)//2
    sharp += 1
assert (count,bad,sharp)==(4034,57,57)
~~~

The two markers do different work: the quarter-turn fiber chooses the finer time coordinate, and reflection in that coordinate gives the first crossing rather than just the bulk cyclic spacing. This distinction also appears in the [Collatz residual DAG archive](https://github.com/eliottcassidy2000/math/commit/29edafbab74c8042d264f5abbab28eec28c43b05), without transferring any Collatz theorem.
