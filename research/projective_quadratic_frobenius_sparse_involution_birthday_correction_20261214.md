# Involutions give the sparse Frobenius ratio, with a birthday correction

The [fixed-size result](https://github.com/eliottcassidy2000/math/blob/30d70c1ffea8ad6616cf726b093a92b620504afe/research/hardy_pgl2_shintani_cycle_index_and_frobenius_stable_density_20261214.md) gives the number of involutions as the leading coefficient at fixed sizes in a quadratic extension. Here is a growing-size strengthening for even q, on the projective line over F_(q²). Let T_k be the number of permutations on k letters with square equal to the identity, and let F_k/N_k be the fraction of projective k-subset classes fixed by quadratic Frobenius. If k≥5 and k/q→β<∞, then

    F_k/N_k = (1+o(1)) T_k q^(3−k) exp(−β+β²/4).

In particular the fixed-size rule is still uniformly valid for k=o(q); at k comparable to q the birthday-type correction is essential. The result is about stable projective classes, not a guarantee that a stable class has a descended representative.

## Dominance remains uniform when the size grows

Use the [quadratic cycle index](https://github.com/eliottcassidy2000/math/blob/2b15158792bfcac6b946a70b7cf25defecac0205/research/projective_subset_frobenius_even_square_fields_coset_closed_census_20261214.md), writing Q=q² and M=(Q−q)/2. Asymptotically only the identity contributes to the ordinary average and only pure Frobenius contributes to the twisted average, uniformly for 5≤k≤Aq for each fixed A.

For fixed k the pure coefficient is of order q^k, of weight order q^−3. The additive twisted class has exponent at most 2 floor(k/4)−1; split and nonsplit classes with torus order d≥3 have exponent at most floor(k/d)−1 after their weight (cycles of size d occur O(q) times, size 2d O(q²) times; axis cycles are bounded). Both exponents are strictly less than k−3 for k≥5. In the ordinary average the identity has exponent 2k−6; every other contributing order has exponent at most 2 floor(k/2)−2, strictly less. There are only a bounded number of contributing orders for fixed k.

For growing k≤Aq, an arbitrary cycle polynomial with all but O(1) singleton/short cycles of length at least d has coefficient ≤exp((k/d)(1+log((Q+1)/k))+O(1)), by evaluation at z=(k/(Q+1))^(1/d) and 1+z^ℓ≤(1+z^d)^(ℓ/d) for ℓ≥d. Use d=3 for nonpure twisted classes, d=2 for nonidentity ordinary classes. The competing pure coefficient is at least binom(M,floor(k/2)) times q+1 if k is odd; the competing ordinary coefficient is binom(Q+1,k). Their logarithms are respectively at least (k/2)log(Q/k)−O_A(k) and k log(Q/k)−O_A(k). Both differences beat the O(log q) penalties from group weights as soon as k grows, since log(Q/k)≥log q−O_A(1). This proves dominance for every admissible sequence k.

## Uniform involutions supply the collision correction

Let J be the number of fixed letters of a uniform involution on k letters, and L=(k−J)/2 its number of two-cycles. The distribution of (J,L) has weights k!/(J! 2^L L!), divided by T_k, and

    [z^k](1+z)^(q+1)(1+z²)^M
       = (q^k T_k/k!) E[ (q+1)_J/q^J · (M)_L/(Q/2)^L ],

where falling factorials account for selecting distinct singleton and pair cycles. As k→∞, J²/k→1 in probability. One quick proof: choosing a pair of marked fixed points or choosing one marked transposition uses the same residual involution. Therefore E[(J)_2]=k−E[J], so E[J]=O(√k). Similarly E[(J)_4]=E[(k−J)(k−J−2)] (mark four fixed letters or two ordered transpositions). Together with (J)_2²=(J)_4+4(J)_3+2(J)_2 these identities give concentration by the second moment (use E[(J)_3]≤√(E[(J)_2] E[(J)_4])+O(k)). Hence if k/q→β, J²/q→β and L/q→β/2. The same limits for β=0 hold if k stays bounded.

Expand the falling factorials on the resulting typical events. The singleton term tends to exp(−β/2). For pairs, M=(Q/2)(1−1/q), so the ratio contributes exp(−β/2−β²/4): the two terms arise from the missing q/2 available pairs and from pair collisions respectively. Their product is bounded above by (1+1/q)^J≤exp(k/q), allowing expectation to pass to the limit. Thus the pure coefficient is asymptotic to (q^k T_k/k!) exp(−β−β²/4). In the ordinary coefficient, binom(Q+1,k) is asymptotic to (Q^k/k!) exp(−β²/2). Combining with the exact group ratio q(q²+1) proves the formula. This uses the involution's orbit partition, not any independent-bit approximation to the finite subset.
