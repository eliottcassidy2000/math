# Growing phase denominator: asymptotic interval fibers and the exact Gaussian transition

2026-12-24. This closes the remaining joint-law question in the [growing-denominator Gaussian bracket](https://github.com/eliottcassidy2000/each-problem/commit/4968c0da3ab190ed35c8d3f71c6d6ced217afa14), conditional on the pinned [Plasma pair lemma T2](https://github.com/plasma-ai/collatz/blob/356812b5f350b4c518d42897b2b8d17495ff7754/paper/parts/p07_machinery/two_paths_common_bits.tex#L123-L156). Finite companion events are not nested, as the [six-bit −17/8 counterexamples](https://github.com/eliottcassidy2000/each-problem/commit/d9484b9baf7657ffb0b280f4f6d790dcbd186858) show. The new point is that they become nested in the diffusive limit.

## Setup
Let r=p/2^b be reduced dyadic rational, allowed to vary with h, T=ord_(2^b)(3), and suppose T/√h→a∈(0,∞), log(2+|r|)=o(h). In each formal depth-h word's endpoint fiber at r, keep the largest odd count. Its fair tape mass is M_h(r). Then

    M_h(r) → erf(a).

More generally, writing L_h for the number of tapes in the endpoint fiber of a uniformly sampled word, set F(j)=erfc(ja) for integer j≥0. The full weak limit is

    P(L_h=ℓ) → ℓ [F(ℓ−1)−2F(ℓ)+F(ℓ+1)],  ℓ=1,2,...

Every fixed positive moment of L_h and E log L_h also converge to those of this distribution. This concerns formal phase fibers, not the stationary law's isotropic-grid entropy or ordinary integer Collatz.

## 1. A stationary partition on the companion index
Use S for the shortcut Collatz map to avoid confusing it with T. For a Haar X∈Z_2, for all integer i define

    Y_i=r+3^(−iT)(X−r),
    Z_i(t)=S^t(Y_i),  q_i(t)=J_t(Y_i)−iT.

Each Y_i is Haar: the translation is 2-adic integral by the defining order condition. Equality of the marked pairs (Z_i(t),q_i(t)) defines an equivalence relation i~_t j which persists at later times, and its law is stationary under translations of the index. Indeed replacing X with Y_k shifts every Y_i to Y_(i+k) and shifts the adjusted counts by a common constant. The relation need not have interval classes at finite time.

The class of zero at time h is in exact bijection with the formal endpoint fiber of the actual parity word of X. If the actual word W has k odds, a distinct formal word V sharing W(r) has l=k+iT for a unique integer i (same-count injectivity, and denominator divisibility). V(Y_i)=W(X) is 2-adic integral, so V is the actual word of Y_i by endpoint integrality and the parity-cylinder bijection; its adjusted count also agrees. Conversely marked coalescence gives W(r)=V(r). The minimum tape is exactly the event that zero is the greatest index in its class. This generalizes the positive-index union of the earlier note to a stationary two-sided equivalence relation.

Define p_h(j)=P(0~_h j). By T2, p_h(j)→F(|j|) for each fixed j: the relative slope is 3^(−jT), the intercept (1−3^(−jT))r has beta=0, and the normalized intercept is bounded by |r|. The same applies at depth floor((1−δ)h), with limiting p=erfc(|j|a/√(1−δ)). Uniformly in j≠0,

    p_h(j) ≤ 2 exp(−j²T²/(2h)),

because the two Bin(h,1/2) counts differ by |j|T. No independence of the two tapes is asserted.

## 2. Intermediate-count first hit implies a true intermediate join

Fix i<j<k. Initially q_i(0)>q_j(0)>q_k(0), and each count changes by zero or one at each step. If i and k have coalesced by t0=floor((1−δ)h), then there is a first t≤t0 where q_j(t) equals q_i(t) or q_k(t). This follows from the order at time zero: a crossing of integer walks with increments in {0,1} cannot skip equality. Select one equal boundary using a fixed tie rule. This is a stopping time in the revealed prefix of X; all arm prefixes through t are determined by the same first t dyadic digits.

At the selected hit, call the boundary arm e. Record the affine words as

    Z_s(t)=(3^(K_s)Y_s+C_s)/2^t,  K_s=J_t(Y_s).

Since K_j−jT=K_e−eT, the coefficient of X−r is common. Therefore the exact surviving gap is

    Z_j(t)−Z_e(t) = ( (3^(K_j)−3^(K_e)) r + C_j−C_e )/2^t.

It is an ordinary integer: the right side is a dyadic rational, and both values belong to Z_2, so the difference belongs to Z[1/2]∩Z_2=Z. This is the important arithmetic condition; count equality alone is not physical coalescence.

Control its ordinary real height before making the stopping selection. Each arm has an iid fair parity word as a marginal, so uniformly over t≤h,

    E[(3^(K_s)/2^t)^(1/2)] = m^t,  m=(√(1/2)+√(3/2))/2<1,
    E[(C_s/2^t)^(1/2)] ≤ B,

where B is absolute. For the second inequality reverse the iid finite word and use subadditivity of square root on the affine series: the geometric sum of m^v times E√(bit/2) is finite. A union bound and Markov show that with probability 1−O(h exp(−√h/2)), all three arms for all t≤h have both nonnegative coefficients ≤exp(√h). In particular the logarithm of 2+the absolute gap at the selected hit is bounded by √h+log(2+|r|)+O(1)=o(h). Importantly the same gap bound at a stopping hit is a condition on its prefix, not on the future; the global union bound merely bounds the probability of a bad prefix.

Conditional on any stopping prefix of length t satisfying that gap bound, Z_e(t) is fresh Haar. Indeed X on the revealed dyadic cylinder has a free Haar tail; the actual affine coefficient is an odd unit times 2^(−t). The other arm is exactly its integer translate. Apply the pinned T2 with d=0, beta=0 and m'=h−t≥δh. The probability of failing to coalesce with equal *additional* odd counts is at most

    C (1+√(log(2+|gap|)))/√(δh) = o(1)

uniformly over good prefixes, for fixed δ>0. If gap=0 success is immediate. This yields true j~_h e with probability 1−o(1) on the event that a hit occurred by t0. We did not condition on the future event i~_(t0) k when applying T2.

The outer pair joining by t0 consequently implies all three belong to one class at h except probability o(1). If it joins at h but not by t0, its probability tends to F(k−i)−erfc((k−i)a/√(1−δ)) by the two T2 marginals and persistence. Let h→∞ first and then δ↓0. We obtain

    P(i~_h k but j not~_h i) → 0.

This proves asymptotic interval convexity on every fixed finite index window. It does NOT assert literal nesting at finite h.

## 3. The exact transition
For minimum probability, the existence of any positive companion j≥2 without the j=1 companion has probability tending to zero: apply the preceding statement to triples (0,1,j) on a fixed window, then truncate the remaining indices by the uniform Gaussian tail. Thus M_h(r)=1−p_h(1)+o(1)→erf(a).

The same proof controls all finite collections of index triples. The zero class stays in a fixed finite index interval with probability arbitrarily close to one uniformly for large h, by summing the Gaussian tail over both signs. Hence every subsequential limit of this stationary equivalence relation has almost surely finite interval classes, and P(0~j)=F(j). An interval class of exact length ℓ has its left endpoint at zero iff 0~ℓ−1 but −1 is excluded and ℓ is excluded. By stationarity and the interval property, its probability equals F(ℓ−1)−2F(ℓ)+F(ℓ+1). The root can occupy any of its ℓ positions, with equal probability by stationarity. This proves the proposed root class law, independently of which subsequence was used. The probabilities are nonnegative by convexity of erfc on [0,∞); summation by parts gives total 1. The Gaussian truncation also gives P(L_h>2R+1)≤sum_(|j|>R) p_h(j), so all moments and E log L_h converge by uniform integrability. For example E L_h→1+2Σ_(j≥1)erfc(ja), and E(1/L_h)→erf(a) by telescoping. Uniform words make the latter exactly the selected minimum-tape mass.

An entropy translation at the **exact formal endpoint**, not a physical grid: H(W|W(r))=E log L_h, so on this growing-denominator scale the loss converges to a finite, explicitly summable function of a. At fixed denominators one instead has the [half-log exact endpoint loss](https://github.com/eliottcassidy2000/each-problem/commit/449186c030c9f82d40e810345972ac7987c24709).

## Archived mechanisms and next question
The [prior affine companion proof](https://github.com/eliottcassidy2000/math/commit/36a8ded6ec17c9eac4ef29ff6dbb222d994e31d6) identifies individual equal endpoints; the first-hit strengthening here distinguishes a meeting of the adjusted count from a meeting of the actual orbit and budgets the latter with the source pair lemma. The [mixed macro dyadic phase dimension](https://github.com/eliottcassidy2000/math/commit/7a9cc5f2c58f5864bada51cbbc40d28c23d37d8a) explains why denominator growth matters. [Source-preserving retries](https://github.com/eliottcassidy2000/math/blob/7aa86d85a019c1b5744e217af7c38e608234b470/05-knowledge/results/session97_overnight_arithmetic_carriers_20261029/controllers/SOURCE_PRESERVING_RETRIES.md) is the archived named-prefix analogue: retain the actual address and use fresh suffix information only after a stopping mark. The stationary interval partition's inter-block correlations, and the comparison with the true stationary real–ternary grid, are further questions. The proof uses T2 as stated; no proof of ordinary integer convergence or of the absolute shtuka follows.
