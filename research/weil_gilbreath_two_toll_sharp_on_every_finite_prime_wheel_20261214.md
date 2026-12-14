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

## Both ribs can pay exactly two tolls on the same packet

The obstruction survives a joint left/right audit on arbitrarily long finite packets. Use the palindrome

    1,2,…,r−1,r, (r+1,r)^k, r−1,…,2,1    (k≥1).

Both end gaps are 1 and every adjacent difference has magnitude 1. Both boundary driver columns are therefore (1,1,0,0,…), so both charge exactly 2m from depth two onward. The total normalized width is r²+kW. Up to residues modulo W, the forward partial sums are T_j on the ramp and two-cycle, and r²−T_j on the descending ramp. It suffices at each p dividing W to choose s such that 1−8s and 1+8(s+r²) are both nonsquares. These two values sum to 4 modulo p because r≡−1/2.

There are exactly (p−χ(−1))/4 ordered ways to write 4 as a sum of two quadratic nonsquares, where χ is the quadratic character modulo p. Indeed, sum (1−χ(a))(1−χ(4−a))/4 over a≠0,4. The two linear character sums are −1 each, and the product sum is −χ(−1). For the latter identity, translate by 2 and use Σ_z χ(z²−4)=−1, obtained by counting (z−y)(z+y)=4 in F_p. The count is positive for every odd p, so CRT gives a joint shift s independent of k. This proves a synchronized two-rib obstruction, not just two separate examples. For W=15 the same shift s=13 works on both ramps. No full prime tuple assertion is made.
