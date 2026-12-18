# Exact blind-erasure sampler at every prime, and over every elementary abelian target

The [two-survivor binary wheel and odd-prime one-round threshold](https://github.com/eliottcassidy2000/math/blob/337a419b1407e25f33f996ba584646dbd220185a/research/littlewood-prouhet-blind-erasure-exact-binary-wheel.md) ask for a fixed equally weighted list of boards whose sum is uniform after any allowed switch deletion. Here **all contributions have weight one**, not arbitrary nonzero field weights. This distinction is essential for odd p. The following gives the exact nonlinear optimum, including when p is below the one-round threshold.

## Theorem

Let m≥s≥1. On each of N equally weighted boards, group i has contribution x_i in the additive group G=(F_p)^h. Every allowed survivor set S has |S|≥s; require sum_{i in S} x_i uniform on G for every such S. (Fixed offsets depending on S do not matter.) Assume each mobile group can take arbitrary contributions in G, and at most s−1 groups are immobile. Then the minimum list size is

    N_min = p^max(h, ceil((m−s+1)/(p−1))).

In particular for target F_p, p=2 gives 2^(m−s+1). For p=3,m=5,s=2 the exact answer is 9 boards, not merely "more than 3." For p=5,m=5,s=2 it is 5. For target F_9 and m=5,s=2 the answer is still 9. This holds for arbitrary nonlinear samples with repeated boards allowed, not just linear codes.

More strongly, **every** feasible equally weighted list has size divisible by this minimum. Here and below the lower bound does not require a group to be mobile or any linearity.

## Lower bound by cyclotomic divisibility

Take a nonzero F_p-linear character of G, written chi(x)=zeta^(ell(x)), where zeta is a primitive p-th root of unity and ell:G→F_p nonzero. Work in the cyclotomic integer ring O=Z[zeta] and put pi=zeta−1. At p, v_pi(p)=p−1 (the familiar Eisenstein polynomial for zeta−1).

For the N boards indexed b form the multilinear polynomial

    F(t_1,...,t_m) = sum_b product_i (1−t_i chi(x_i(b))).

Its coefficient at product_{i∈S} t_i is (−1)^|S| times the character sum for that survivor set. Uniformity makes every coefficient of total degree ≥s vanish, so deg F≤s−1. Yet for every choice t_i∈{1,zeta}, every summand is divisible by pi^m: each individual factor is 1 minus a p-th root of unity. Consequently F on this entire two-point grid is divisible by pi^m.

Set T(y)=F(1+pi y_1,...,1+pi y_m). It is multilinear of degree at most s−1. Its values on {0,1}^m all lie in pi^m O, so the ordinary finite-difference/Möbius inversion on that cube makes *each monomial coefficient* lie in pi^m O. To recover the original constant term, evaluate at y_i=−1/pi. Any term divides its coefficient by at most pi^(s−1). Therefore

    N = F(0,...,0) lies in pi^(m−s+1) O.

Since N is an ordinary integer, p^ceil((m−s+1)/(p−1)) divides N. Also p^h divides N because a uniform output has p^h equiprobable values. These two powers of p imply the stated divisibility. The proof is a local polynomial interpolation argument with an exact denominator loss; no assumption of independent switches or of a linear sampler occurs.

## Attaining bank

Put r=max(h,ceil((m−s+1)/(p−1))). In K=F_(p^r), choose a basis over F_p. Pin s−1 group contributions to zero, including all immobile groups. Give the other m−s+1 groups nonzero coefficients a_i, made by repeating basis vectors at most p−1 times each. There are enough basis slots, and no nonempty subset of these coefficients sums to zero. Choose any surjective F_p-linear map L:K→G. On the board indexed by u∈K use

    x_i(u) = L(a_i u).

For a survivor set of size at least s, at least one nonzero coefficient survives; their sum a_S is nonzero, so multiplication by a_S permutes K. Its image under L is exactly uniform on G. All p^r boards give the desired list. This is the zero-sum-free basis-packing mechanism, coupled to the field's multiplication to turn every nonzero sum into a surjection. It matches the lower bound for nonlinear samplers.

If the target is a product of elementary abelian groups at different primes, its exact budget is the product of these minima (one may use different pinned groups so long as fieldwise mobility permits it). Lower bounds for each p divide N and are coprime. The product of the component lists attains the product. This describes squarefree CRT wheels and simultaneous vector-valued finite-field registers.

For cyclic p-power target Z/p^h the same lower bound follows by reducing modulo p, along with p^h|N, but the field multiplication construction does not automatically lift. For example with two active groups, s=1, p=2, h=2, a four-board sample cannot have both columns and their sum be permutations of Z/4: summing values in either column gives 2 mod 4, while their sum gives 0 instead of 2. Do not identify cyclic p-power recovery with the additive field target.

## Concrete checks and interpretation

Exact field replay tested every allowed survivor set in six examples: (p,r,h,m,s) = (2,3,2,5,3), (2,4,1,5,2), (3,2,1,5,2), (3,3,2,8,3), (5,2,2,8,2), and (3,4,1,8,1). The respective board totals are 8,16,9,27,25,81 and the survivor-set counts checked are 16,26,26,219,247,255 (789 total). Each table was exactly uniform.

For the 526-mark, five-group degree-six library with up to three erasures, the group model has m=5,s=2. Modulo the first unlocked binary digit the cost is 16 (agrees with Littlewood); at a mobile prime 3 it is 9, whereas at prime 5 and any larger prime it is just that prime. If one group is immobile, pin it. At a fixed odd radix these are attainable by repeated disjoint copies allowing each remaining group to realize any specified contribution modulo p. Physical copies may increase the mark/slot cost; this theorem counts sample boards only.

If survivor weights are arbitrary nonzero elements rather than all one, our repeated-basis construction is not adequate (opposite weights can cancel two groups). Exactly-two survival is also different, involving pairwise orthogonality instead of vanishing all high-degree coefficients. Neither is the present upward-closed sum problem.

## Archive translations

- [All-modulus context clocks and determinant-gap stability](https://github.com/eliottcassidy2000/math/commit/9c7eb0b13e48e68b8fd076feccbf56d04cdd54aa) records stability from tournament order 526 and exact context models for each modulus. It is an independent occurrence of 526, not the Prouhet erasure mark count. The useful principle is to retain the actual marked context, not infer it from a global count.
- [Skew-Sylvester tournament doubling](https://github.com/eliottcassidy2000/math/commit/1bb7638704d0d03a0f91ac69784626f58c460f73) gives a Walsh-like recursion and the exact Chebyshev square law for the doubled skew matrix. Walsh distinct characters give the binary case, while the cyclotomic interpolation here is needed at odd primes; these are not the same read model as recovering a tournament from spectral data.
- [Narrow-class biquadratic residual](https://github.com/eliottcassidy2000/math/commit/df6d630050bc590b57ca486aecc80780363bfc2d) records the norm-positive fundamental unit in Q(sqrt(21)) and a proposed Cayley-complex certificate of its residual; its proposed connection is not a proof. Here the divisibility is actually established in the cyclotomic local ring, and the field-extension construction separately realizes the required additive output.

This concerns an exact abstract wheel sampler, not the distribution weighted by actual primality. The Hardy–Littlewood triangle deficit remains open.
