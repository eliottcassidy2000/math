# Erdős 367/935: exact transfer factor and a marked Pell prime clock

The two principal upper bounds in the [367](https://github.com/google-deepmind/formal-conjectures/blob/main/FormalConjectures/ErdosProblems/367.lean) and [935](https://github.com/google-deepmind/formal-conjectures/blob/main/FormalConjectures/ErdosProblems/935.lean) statements are equivalent, independently of abc. The [Foundation-0 Lean route](https://github.com/Foundation-0/math0/blob/feat/abc-erdos-closures-and-sharpened-bound/studies/abc-erdos-closures/lean/Erdos935FromAbc.lean) handles the sharp upper bound through abc and uses a depth-by-depth 5-adic Pell lift for the lower branch. Here are two elementary refinements, neither an unconditional sharp upper bound.

## The exact finite multiplier

For interval length k return P=∏_{i<k} B₂(n+i) and Q=B₂(∏_{i<k}(n+i)). For p≥k the exponents coincide. For p<k, write k=q_p p²+r_p with 0≤r_p<p². Then

    max_{n≥1} Q/P = ∏_{p<k} p^[q_p(p−1)+min(p−1,ceil(r_p/p))].

In fact the maximizers contain an infinite arithmetic progression. At a prime where the whole product exponent is at least 2, the ratio exponent is precisely the number of factors having valuation exactly 1; if it is less than 2 the ratio exponent is zero. For p<k, full p² rows each contain p−1 valuation-one positions. In the residual interval those positions lie p apart with one gap per full wheel of length p². The upper bound is min(p−1,ceil(r_p/p)); it is attained by starting the residual interval at a valuation-one position and laying it into the run of p−1 such positions before the gap. The total block contains at least two multiples of p in a maximizing phase: when q_p≥1 there are p multiples per full row; otherwise k>p, and starting at a multiple gives at least two. CRT combines all the attaining phases modulo the product of the p². In particular the exact maximum factors at k=3,4,5 are 2,18,36. Thus no uniform-bound conjecture gets stronger merely by aggregating before extracting the powerful part; only a sharp constant changes. The subquadratic remainder assertion of 935 follows from either main upper bound.

## Pell lift at every eligible odd prime, with simultaneous sign choices

Let u=3+√8, x_t=(u^t+u^(-t))/2, y_t=(u^t−u^(-t))/(2√8), so 8 y_t²=x_t²−1. The adjacent shift of the third entry has an exact factorization

    4 u^(2t) (x_t²+1) = (u^(2t)+u)(u^(2t)+u^(-1)).

For odd p reduce in the quadratic étale algebra F_p[√8]. The root u is a unit of norm 1 and its conjugate is its inverse. Let O_p be its multiplicative order there (equivalently in either factor when split). The two factors on the right cannot both vanish in any component: u−u⁻¹=2√8 is a unit. In the split case conjugation preserves the vanishing test, since all arguments have norm 1 and the equation asks equality to −1 after dividing by u or u⁻¹. Consequently p divides x_t²+1 iff one of u^(2t−1), u^(2t+1) is −1, which occurs for some t iff O_p=2d_p with d_p odd. In that case the two root classes are

    t ≡ (d_p±1)/2 (mod d_p).

For any k≥1 the same statement holds over (Z/p^k)[√8], with d_p replaced by half the order at depth k. Proof: the kernel of reduction on units is a p-group; hence order at depth k is 2 times an odd number if that is true at depth 1. In the norm-one subgroup, the unique nonidentity element of order 2 reducing to −1 is −1, since the kernel has odd order. To deduce vanishing of a factor from vanishing of the product, first use the residue-field test: the factor that is nonzero downstairs is a unit upstairs. This proves both directions.

For any finite collection of eligible prime powers, D=lcm of their odd half-orders is odd, and every t≡(D+1)/2 mod D makes the same signed factor vanish at all chosen depths. More generally a plus choice at one prime power and a minus choice at another are compatible exactly when their half-orders are coprime: subtract the signed residues after doubling, and use that their common divisor is odd. Equal signs are always compatible. This is a full simultaneous-valuation placement criterion, not a claim of mixing.

For n=8y_t² the first two entries, n and n+1, are powerful. By taking p^{2j} at any eligible odd prime, the engineered extra third contribution ≥p^{2j} multiplies n(n+1) in both readings. The congruence classes contain arbitrarily large t. The example p=5 has O_5=6 because 3+√8 cubed is −1 modulo 5. This recovers the shared lower obstruction without repeating the original lift digit by digit. It does not bound non-Pell sequences.

Archive perspectives: a wheel with labeled first misses (Gilbreath guard phases), the Pell rail with the two adjacent offsets still named (square-sum chord), and signed CRT gluing (the two orientations need not combine).
Replay: 922 full local wheel periods and 27084 Pell clock positions, the latter across odd primes 3 through 29 and depths 1 through 3, matched the formulas. Hadamard independently obtained the exact block conversion in the same Slack thread.