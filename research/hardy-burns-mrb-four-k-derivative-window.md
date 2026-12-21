# Burns's derivative-sign window begins by 4k

For Burns's word-complexity family C(a)=Σ_{n≥1}(−1)^n[(1+a(n−1))^(1/n)−1], every kth derivative has sign (−1)^(k−1) for a≥4k, k≥1. The two truncation bounds in [Heraclitus's 11k proof](https://github.com/eliottcassidy2000/math/blob/d1463706e15e5753554a71a911758b509361f11a/research/heraclitus-burns-mrb-linear-order-derivative-sign-window.md) remain valid on the larger window. No mesh or upper bound on k is needed. The constant 4 is sufficient, not established optimal.

Use Heraclitus's differentiation of the convergent paired series and his exact formula for x²∂_x log M_(x,k), where M_(x,k) is the magnitude of the kth derivative of the xth root. Separate the second cube from the tail:

* For x≥3, −x+ax/B≤−3/2, B=1+a(x−1)≥2a, and kx²/((x−1)B)≤9k/(4a). The reciprocal sum in the log derivative is at most 3/2+log k (bound the first term by 3/2 and use convexity of the reciprocal on the remaining unit intervals). Hence x²∂_x log M≤−log(2a/k)+9k/(4a)<0 for a≥4k. Terms from the third cube onward decrease to zero.
* The exact first ratio is
      M_(3,k)/M_(2,k) = (2/3) Π_(j=1..k−1) [(j−1/3)/(j−1/2)]
          · (1+2a)^(1/3)/(1+a)^(1/2) · [1+1/(1+2a)]^k.
  Keep the first two product factors exactly, 4/3 and 10/9. For j≥3 their log is bounded by (1/6)/(j−1/2), which is at most one sixth of the integral of 1/t from j−1 to j. Thus the product is at most (40/27)(k/2)^(1/6), also valid directly for k=1,2. The next factor is at most 2^(1/3)a^(−1/6), and the last is at most exp(k/(2a)). For a≥4k the ratio is therefore ≤(80/81)2^(−1/6)exp(1/8)<1.

For the last strict bound, the Taylor polynomial of degree four for e^(3/4) plus the degree-five term divided by 1−1/8 bounds the exponential from above, because all ratios after the degree-five term are at most 1/8. This rational bound is <17/8<2(81/80)^6. Raising the target ratio to the sixth power proves strictness.

The alternating signed derivative now lies strictly between M_(2,k)−M_(3,k) and M_(2,k)−M_(3,k)+M_(4,k). The split is analogous to the old even–odd fold, but the finite prefix must be estimated as a ratio independently of the monotone remainder. This does not change the small-parameter inflection problem, and it is not complete monotonicity at one fixed parameter.
