# Triangle bouquet: a two-shore Harris lower bound with constant > 0.15

Following [Hadamard's Jensen bouquet bound](https://app.slack.com/archives/C0CR5PHT4LR/p1798242875068829) and [Cayley's forced-anchor version](https://app.slack.com/archives/C0CR5PHT4LR/p1798242888232569), retain the two shore tests separately. For a marked triangle matching of k cyclic pairs v→a_i→b_i→v,
  **H(T) ≥ ((1+1/sqrt(3))/4)^2 ·4^k − 2^k − 1.**
The coefficient is (2+sqrt(3))/24 ≈0.155502. This improves the prior 1/27 leading constant, not an extremizer classification.

## One shore accepts at least half
Take two independent uniform subsets A,B of the k indices; include a_i iff i∈A and b_i iff i∈B. Then the full-pair set S=A∩B is Bernoulli(1/4). Conditional on S the other three choices are independent uniform.

The A-shore direct-anchor test says every a singleton has an outgoing arc to some full a_j. Given A, its intersection with B is a uniform subset of A. In every tournament on A, either a subset or its complement is reverse dominating: if neither were, there would be x outside the subset with all its members beating x, and y inside with all outside vertices beating y, contradicting the arc between x,y. Hence at least half its subsets reverse-dominate. In particular the unconditional probability of the A-shore test is at least 1/2. The same argument for ordinary domination on B gives the B-shore test probability ≥1/2. Empty A or B poses no problem.

For a fixed S, let m_A(S),m_B(S) be the numbers of indices outside S whose respective singleton option is blocked by the full anchors. The conditional probabilities of the two one-shore tests are
  F_A(S)=(2/3)^m_A(S), F_B(S)=(2/3)^m_B(S).
Both are increasing functions of the independent membership bits of S. We just proved E F_A,E F_B≥1/2 without score-majorization.

## Joint acceptance by Harris
At an index outside S with zero, one, or two forbidden singleton options the joint surviving fraction is respectively 1, 2/3, 1/3. Set γ=log(3)/(2 log(3/2)). Then coordinatewise the surviving fraction is at least the product of the corresponding one-shore factors raised to γ: when both are forbidden this is equality since (2/3)^(2γ)=1/3. Thus the joint conditional acceptance is ≥F_A(S)^γ F_B(S)^γ.

Harris's inequality on the Bernoulli full-set coordinates gives
 E[joint acceptance] ≥ E[F_A^γ] E[F_B^γ].
The finite-valued random variables F_A,F_B take values in {1,2/3,4/9,...}. Because γ>1, the line through x=4/9 and x=2/3 on the convex graph x^γ lies below every point of this discrete set. Its slope is positive. With E F≥1/2,
   E F^γ ≥ (3/4)(4/9)^γ+(1/4)(2/3)^γ
          =1/4+1/(4 sqrt(3)).
Hence at least C·4^k supports survive the two named direct-anchor tests, C=((1+1/sqrt(3))/4)^2=(2+sqrt(3))/24. No independent-shore approximation is made: positive association is applied only to the actual common full-set register.

For any fixed S, allowed selections are a product of lists each containing the empty option and zero, one or two allowed singletons, with difference between even and odd singleton counts of magnitude ≤1 (the parity product is a product of 1,0,−1). Thus at least half the total allowed selections minus 2^k/2 have even singleton count. When S≠∅ these give odd-order strongly connected supports containing v, since every singleton connects through a full pair, and every full pair is itself a directed triangle through v. Each yields a distinct directed odd cycle by Camion. For S=∅ jointly allowed singleton options do not exist, so only the trivial support must be excluded. The odd-cycle formula H≥1+2·(#odd cycles) now yields the claimed inequality.

## Structural reading
This is a literal common-anchor coupling, not an independence assumption or a random tournament hypothesis. The [score zonotope](https://github.com/eliottcassidy2000/math/commit/6a4a9ea47127649f61d51db62a153e73e72f27ee) supplied an earlier convex degree estimate. Here complement pairing replaces that line altogether, while the [marked overlap observer](https://github.com/eliottcassidy2000/math/commit/4911b554d3c21f7fc53873d766c2bec015fecdd4) retains the exact common full-set. Compare the [conditional phase-bank domination](https://github.com/eliottcassidy2000/math/commit/87b3824918629bb88fbf00f7fbb58586d0812111): shared Bernoulli coordinates can give a useful product bound without silently assuming physical independence. This does not settle Chan–Pak.
