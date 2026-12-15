# Pollock pairs with prime indices: every congruence, but a divisor-braid gap

The old [two-slot theorem](https://github.com/eliottcassidy2000/math/blob/6c569d480e32ede605b5a9c7299aa427931da771/05-knowledge/results/carry_prime_axes_simplex_polygonal_local_global_pollock_20261208.md) says two tetrahedrals suffice modulo every modulus. In fact this is true even if both **indices are distinct arbitrarily large primes congruent to −1 modulo 6**. In the integers themselves there is a different exact cutoff: every sufficiently large clustered p²qr from the [divisor-braid family](https://github.com/eliottcassidy2000/math/blob/6c569d480e32ede605b5a9c7299aa427931da771/05-knowledge/results/arithmetic_braids_20260917_divisors.md) is missing from the two-tetrahedral sumset, even with arbitrary indices. This does not decide Pollock's five-slot conjecture.

## Why prime indices cost no congruence classes

Write T_n=n(n+1)(n+2)/6 and F(x)=T_(x−1)=(x³−x)/6. Fix a modulus M and a target residue.

* At a prime l>=5 dividing M, the cubic image modulo l has size (2l+χ_l(−3))/3>l/2, by the [conic value-count argument](https://github.com/eliottcassidy2000/math/blob/6c569d480e32ede605b5a9c7299aa427931da771/05-knowledge/results/pollock_erdos50_20261207/PAIR-SELECTORS.md). Thus any target is a sum of two image values. Each image value has a simple preimage: a double root leaves a distinct simple one, and the cubic has no triple root. For a nonzero value that preimage is not x=1; for the zero value choose x=0, which is simple. Hence both indices x−1 can be chosen nonzero modulo l and the pair lifts to every l-power without losing that condition.
* At 2 and 3 use x=6u. Then F(6u)=36u³−u is congruent to −u and has unit derivative. One slot represents every residue at each such prime power, and the other can be set to zero there. The indices are still −1 modulo both 2 and 3.

Combine the local input residues by the Chinese remainder theorem, keeping the x=0 mod 6 requirement even if M has no factors 2 or 3. Include the extra input digit at denominator primes, or use the polynomial in u on those patches directly. Each resulting index progression is coprime to its modulus. By Dirichlet, each progression contains infinitely many primes, so the two indices can be chosen distinct and as large as desired. This is independent application to two separate progressions, not a simultaneous prime-tuple conjecture. For example the residue 7 of 343867 modulo 60 is already hit by T_11+T_521=23706307. The numerical heights are the information the prime-index congruence model does not control.

## An absolute-size obstruction on the p²qr branch

For a genuine representation N=T_a+T_b with a,b>=0 and N>=2, put s=a+b+2 and d=a−b. The [old elliptic/Pell chart](https://github.com/eliottcassidy2000/math/blob/6c569d480e32ede605b5a9c7299aa427931da771/05-knowledge/results/pollock_erdos50_20261207/PAIR-SELECTORS.md) gives

    24N=s(s²+3d²−4),   s divides 6N,   (6N)^(1/3) <= s <= (36N)^(1/3).

The inequalities follow from s>=4 and |d|<=s−2, so they do not assume the indices nearly equal. Now suppose N=p²qr with distinct primes all in [P,CP], C>=1, and P>36 C³. Any candidate s divides 6N, with its factor of 6 separated. If it uses at most one of these large prime factors counting multiplicity, s<=6CP<(6N)^(1/3). If it uses two or more, s>=P²>(36N)^(1/3). Both contradict the required height window. For example 101²·103·107=112427221 admits no pair.

The prime branch p similarly cannot give a pair once p>36; the interval and divisor test force an intermediate factor that a prime does not have. The cube branch p³ is different: s=2p can sit at the correct scale, and the same [archived calculation](https://github.com/eliottcassidy2000/math/blob/6c569d480e32ede605b5a9c7299aa427931da771/05-knowledge/results/pollock_erdos50_20261207/PAIR-SELECTORS.md) reduces the large-prime case to 3v²=2p²+1. At p=109 it really works: 109³=T_197+T_19. Thus the three braid shapes have a second exact distinction as targets: the cube is the degree-three scale resonance, whereas the clustered four-factor shape falls between divisor scales. A modular bank cannot demonstrate this missing integer factor. Nor does the two-slot obstruction imply anything against five-slot Pollock.
