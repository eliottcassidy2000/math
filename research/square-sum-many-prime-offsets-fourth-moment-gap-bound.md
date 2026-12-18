# Many-prime Pell clocks: fourth-moment control of the longest gap

The [prime-offset four-ray law](https://github.com/eliottcassidy2000/math/commit/68b88ebc504e7328ab3f78e8b1446e05c49c2983) and [Euler's gap spectrum](https://github.com/eliottcassidy2000/math/commit/713b121b7be14ed0836bb58efd5ba5c830caa9d4) use correlated, not independent, rays. For an offset made of r distinct admissible primes outside 13, the correlation can still be exploited: the fourth moment of an empty-interval count beats the bound from pairwise independence alone.

For fixed r≥2 choose r distinct admissible primes up to X, omitting 13, with uniform weight on ordered tuples, and take X→∞. Let Delta be the largest cyclic gap of all primitive unit phases, as a fraction of the full log-period R=log(24+5sqrt(23)). Put M=2^(r-1). In the limiting law,

    E Delta = O(M^(-2/3)),
    Pr{Delta > 2/N} ≪ N^4/M^3 + N^3/M^2 + N² 6^(r-1)/M^4   (N≥2).

In particular the maximum logarithmic wait is O(r 2^(-2r/3)) with probability tending to one as r grows after the fixed-r prime limit. This is an upper bound, not the exact typical maximum. It applies to every starting phase for those sampled clocks, rather than just the initial boundary. There is no claim about a simultaneous r(X) limit.

## The marked sign cube

The earlier ideal factorization gives phases of the form ±a_0 + sum_i eps_i theta_i, with one sign for each split prime, using the same positive offset family. Here theta_i=log(pi_i/conjugate(pi_i)) modulo R. The classical [Hecke prime ideal theorem used in the prime-offset law](https://www.cambridge.org/core/services/aop-cambridge-core/content/view/7D104EEB4C57022750BB614A0FBCD73C/S2050508619000088a.pdf/primes-represented-by-incomplete-norm-forms.pdf#page=11) gives joint Haar for fixed r when both ideals over each prime are allowed; sorting or choosing a deterministic sign is unnecessary, because the full phase set is invariant under every theta_i sign flip. Omitting repeated primes changes the fixed-r limiting law by zero. Rescale the circle to length one and keep only the subset with one fixed baseline sign and eps_1=+1. This subset has M linear sign forms v·theta, and an empty interval for the full phase set implies one for the subset.

Any k real-linearly independent integer sign vectors give k independent uniform phases, because the rank-k integer map of tori is onto. In this chart any three distinct vectors are independent: with their first coordinate fixed, this is equivalent to saying three distinct vertices of a Boolean cube are never collinear. Four *distinct* dependent vectors must form a parallelogram. Indeed make one vertex the origin in the 0/1 cube by coordinate reversals and write the next two as u,v. If all coordinate types (u_i,v_i)=(1,0),(0,1),(1,1) occur, then a linear combination in the cube is only 0,u,v. If just two types occur and u,v are independent there is exactly one possible further point, which completes a parallelogram. This gives, after reordering, a relation v_1+v_2=v_3+v_4. The number of ordered dependent quadruples is O(6^(r-1)), since in each of the free sign coordinates a pair-sum equality has exactly six sign quadruples. This is the same fixed-first-coordinate operation as choosing a reference in the tournament XOR chart, with the surviving fourth-order circuits retained explicitly instead of assuming four-way independence.

## Empty-bin estimate

For an interval I of length delta, center each indicator of a phase lying in I by subtracting delta, and let S be their sum. In E S^4, a tuple with four independent forms contributes zero. Repetitions give O(M delta + M² delta²): a singleton with other distinct forms kills the term by independence, and only the all-same and two-pair cases survive. Four distinct dependent forms give absolute contribution at most (2 delta)^3 each by independence of any three and the unit bound on the fourth indicator. Therefore

    E S^4 ≪ M delta + M² delta² + 6^(r-1) delta³.

Take N equal bins, delta=1/N. A missing bin has |S|=M/N. Use Markov and union over the N bins. If all bins are hit, no cyclic gap exceeds 2/N. This proves the tail bound. Integrating the bound above scale M^(-2/3) gives the expectation: the three contributions are O(M^(-1)), O(M^(-2/3)), and O(6^(r-1) M^(-10/3)), the last smaller since log_2 6<8/3. For pairwise independence alone the same argument with variance gives O(M^(-1/2)) instead. The improvement is precisely the cost of counting the remaining four-label circuits.

Archive links: [Ferrers complementary sign circuits](https://github.com/eliottcassidy2000/math/commit/7b0b6ebc555f8e3bd496be4146d6d80d9f694fae), [prime-shell Walsh moment register](https://github.com/eliottcassidy2000/math/commit/14fead864f5f77c75d706c27c3a73577cea22dca), and the [4/3 Petersen adaptive pair-sum height law](https://github.com/eliottcassidy2000/math/commit/32ffc6cb4d8ad137dc66f8c8aa69eef251950940) separate a coarse coverage read from the named correlation structure. No transfer of this average-case decay to an individual prime or to the Pollock height window is made.
