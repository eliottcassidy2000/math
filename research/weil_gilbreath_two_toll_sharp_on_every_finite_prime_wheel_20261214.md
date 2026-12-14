# No fixed prime wheel forces a third toll on a Gilbreath rib

The [actual-prime two-toll theorem](https://github.com/eliottcassidy2000/math/blob/aecfb2835a7f7774a010171f5942eafa83b36af6/research/gilbreath_hot_rib_two_toll_prime_bound_20261214.md) rules out a rib driver sum only m at sufficient depth: it would force consecutive primes in a constant short progression. Can the same strategy force a third toll by checking more fixed small primes? **Not using only the interior wheel restrictions.** For every finite set of missing odd primes, one positive inside gap tape has exactly 2m of driver charge at every depth at least two, while the modeled prime positions avoid every divisor in that wheel.

Let W be a nonempty squarefree product of odd primes not dividing m. Let r=(W−1)/2. In units of m, use the inside half-gap tape

    1,2,…,r, r+1,r,r+1,r,r+1,r,…

All adjacent gap differences have absolute value 1. Consequently the first column of its difference array is exactly (1,1,0,0,…), including on every finite prefix of length at least two. The physical width of the tape grows indefinitely, but its driver charge is exactly 2m.

## A triangular-number ramp and a half-turn cycle

Write T_j=j(j+1)/2. The successive partial sums of the ramp are T_0,…,T_r. After the ramp the partial sums alternate **mod W** between T_r and T_{r+1}, since r+(r+1)=W. At each prime p dividing W, choose a residue s_p such that 1−8s_p is a quadratic nonresidue. This ensures s_p+T_j never vanishes modulo p, because

    8 T_j + 1 = (2j+1)^2.

Use CRT to join the s_p into s modulo W. Take the modeled running positions to be P+2m times the gap partial sums, with P≡2m·s (mod W) and P in the chosen reduced class a mod 2m. The two requirements are compatible. Every position is in class a and avoids divisibility by all primes dividing W, and the periodic tail preserves those properties forever. For W=15 one can choose s=13; the ramp is (1,2,3,4,5,6,7) and the tail alternates 8,7. Its two terminal residue classes are 11 and 4 modulo 15.

For any m and outside seed B>2m, the unreflected rib fed these drivers has height exactly B−2m at every depth at least two. This last statement is about the fold; no assertion is made that exterior seeds or modeled interior positions are consecutive primes. The construction does not exclude other prime divisors, ensure tuple admissibility for arbitrary lengths, or pass a wheel growing with the tape length. The barrier is to a proof based solely on any one fixed interior wheel.

Archive ingredients: the [four-zero figurate chart](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/figurate-four-zero-grid-curried-gilbreath-carry.md) suggests the triangular ramp; the [last-dominant-driver atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/cross-fold-seams/gilbreath-last-dominant-driver-top-safe-band.md) separates total fold charge from physical width; and the [isolated unit phase](https://github.com/eliottcassidy2000/math/blob/0cf89a8c467cb316d9a51b5f9325802700cf0791/research/gilbreath_actual_prime_ribs_isolated_unit_phase_20261214.md) motivates choosing a fine residue condition independently of the original marked class.
