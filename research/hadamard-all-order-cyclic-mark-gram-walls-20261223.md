# Arbitrarily high-order cyclic orbit Gram walls (pass 143)

Directory 000082: operational technology excluded. Independent extension of [three-mark wall](https://github.com/eliottcassidy2000/math/commit/7d3ade5f74bfa21872f4c55a0a2fb2cd3f752d29), inspired by the real-positivity issue in the absolute comparison framework. For every integer k>=3 we construct an explicit finite family of cyclic k-mark mask orbits whose exact positive-semidefinite locus for exp(−s*orbit-Hamming-distance) is

    {0} union [s_k,infinity),
    sum_{j=0}^{k−2} exp(2 s_k j) = binom(k,2).

Strict positive-definiteness occurs for s>s_k. Moreover

    s_k = [log k + log log k − log 2 + o(1)]/[2(k−1)].

Thus genuine forbidden fractional walls occur at arbitrarily small positive exponents across this family. This is different from ordinary unquotiented Hamming or averaged features, which are positive at every nonnegative exponent.

## Construction and proof
Choose n>3 binom(k,3)^2+2. Greedily select k-subsets of [n] with pairwise intersections <=2: each chosen k-set excludes at most binom(k,3)binom(n−3,k−3) candidates (share a triple). Thus at least binom(n,3)/binom(k,3)^2 choices occur, strictly greater than binom(n,2). This deterministic finite greedy selection suffices.

Place the n labels on a Golomb ruler G_i=2n² i+i², i=0,...,n−1. Every positive difference (j−i)(2n²+i+j) is unique: integer quotient by 2n² reveals j−i since residual <2n², then residual reveals i+j. Embed in cyclic order q>2 max G (odd q allowed), so positive differences are distinct even as unoriented cyclic differences. The selected k-subsets give distinct rotation orbits: a full equal alignment would imply every pair difference is shared, impossible for >2 marks. Two different masks can align at most two marks; if their original subsets share a pair, they align two; otherwise no pair difference agrees and they align only one. Thus orbit distances 2(k−2) or 2(k−1).

Let B be incidence matrix of selected subsets against all named pair differences, each row has D=binom(k,2) ones, any distinct pair of rows shares at most one. Number of rows >binom(n,2), so ker B^T nonzero and orthogonal to ones. Set t=exp(−2s). Then

    K_s = (1−t^[k−1])I + (t^[k−2]−t^[k−1])(B B^T−D I) + t^[k−1] J
        = (1−t)[(sum_{j=0}^{k−2}t^j − D t^[k−2])I + t^[k−2] B B^T] + t^[k−1] J.

For 0<t<1, positivity equivalent to sign of the scalar I coefficient, since the remaining terms are PSD and vanish on ker B^T. Dividing by t^[k−2] gives the exact exponential sum condition. The sum grows strictly from k−1 to infinity as s grows from zero, so exactly one positive threshold. At s0 K=J, below threshold negative direction, at threshold nullspace, above strictly positive.

## Asymptotic
Let y=2s_k(k−1). Bounding the exponential sum by its largest term and (k−1) times that term puts y between log k−O(1) and 2log k+O(1). Exact geometric sum is (e^y−1)/(e^[y/(k−1)]−1)=k(k−1)/2. Hence e^y−1=(k y/2)(1+o(1)), implying y=log k+log y−log2+o(1), then y=log k+log log k−log2+o(1). For k3 D3 recovers log2/2. This family uses pure graph geometry and a deterministic greedy packing, no statistical assumption.

## Atlas roots
- [Cyclic-lattice complement congruence](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/cyclic-lattice-critical-random-complement-congruence.md): a parameter scale separating two regimes.
- [CRT Hamming slice raises Helly order](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/crt-hamming-slice-raises-helly-order.md): global slice restricts admissible joint geometry.
- [Affine swap extra digit](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/affine-swap-cubes-primitive-lifts-and-one-extra-ternary-digit.md): transport the missing register only where actual overlap requires.

Gauss's prime-power image kernel exhibits a different rank threshold; here it is the physical pair-incidence rank deficiency that produces the exact wall. This is a finite comparison model, not a proof of Weil positivity or GRH.
