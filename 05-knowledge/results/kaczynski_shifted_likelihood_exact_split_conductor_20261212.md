# The leading shifted-valuation gluing constant is a split-order conductor

2026-12-12. Evaluates the finite bad-prime factors in [Euler's sharp same-integer compression constant](https://app.slack.com/archives/C0CR5PHT4LR/p1797058214603589), following [Gauss's shifted Ferrers gluing](https://github.com/eliottcassidy2000/math/commit/9b5831b9800a3ebd8a03d9ff811622401a90b455). It connects that analytic constant to the same pure-branch conductor that appears in the [finite cyclotomic gluing test](https://github.com/eliottcassidy2000/math/commit/762028bd646e76039467a76afa08597cf09f2438).

Let a_1,…,a_k be distinct integers and F(T)=∏_j(T−a_j). At a prime p let P_p be the joint valuation law of v_p(x−a_j) for one Haar integer x, and Q_p the product of the independent valuation laws. The maximum local likelihood is exactly

    L_p^* = p^max_j v_p(F'(a_j)) / (1−1/p)^(k−1).

There is no need to enumerate valuation cells at a bad prime.

Indeed take any realizable finite valuation list (v_i), set M=max v_i and choose j with v_j=M. The list fixes x modulo p^M; at the next digit it excludes c≥1 child residues, those occupied by at least one shift whose value is M. Its true probability is p^(−M)(1−c/p), whereas the independent probability is p^(−Σv_i)(1−1/p)^k. By ultrametricity v_i=v_p(a_i−a_j) if v_i<M and v_i≤v_p(a_i−a_j) if v_i=M, for i≠j. Also c≥1. These two bounds give the upper estimate. To attain it, choose a maximizing j and choose x with v_p(x−a_j) greater than every pairwise collision depth. The maximum entry is then unique, c=1, and all other entries equal v_p(a_i−a_j). The same proof works when M=0 and at p=2. Null infinite-valuation cells are irrelevant.

Thus Euler's sharp leading global constant is

    e^(γ(k−1)) lcm_j |F'(a_j)|.

This lcm is exactly the conductor exponent of the split integral order A=Z[T]/F(T) inside B=Z^k. Namely, a polynomial whose evaluation is supported only at j must be divisible over Q by ∏_(i≠j)(T−a_i); because the divisor is monic, the quotient is integral whenever the representative is. Therefore the maximal pure j-branch ideal inside A is F'(a_j) Z. These pure ideals give the conductor C={b∈B:bB⊂A}. The least positive n with nB⊂A equals the least with nB⊂C since nB is already an ideal, and is exactly the displayed lcm. In particular the relevant quantity is an exponent of the overlap, not its determinant or an unmarked discriminant.

This formula also tests the difference between local optimization and one fixed mark. If the same j must witness every prime's maximum, the best possible integer factor is max_j |F'(a_j)|, not the lcm. For shifts 0,2,5 the three branch integers are 10,6,15, the lcm is 30, and no branch attains it. As a growing family take shifts 0,n,2n+1: the three pair gaps n,n+1,2n+1 are pairwise coprime, so the lcm is their product while each branch integer retains only two of them. The ratio grows linearly. This is a concrete same-frame warning for integral comparison; it is not a construction of an absolute shtuka.
