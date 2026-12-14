# A prime-density reversal between two equal-rank Gilbreath masks

The [winner-cone lattice-volume calculation](https://github.com/eliottcassidy2000/math/commit/f514d359a5ca07ecaf5ba5966d06517c13d83b14) and [prime forms on the tie lattice](https://github.com/eliottcassidy2000/abstract-structures/commit/27982290db5894bf6a785b068568f371c76e90e4) together distinguish two different densities.

Fix five points in [1,X]. Mask A has gaps (a,a,a+b,a+2b); mask B has gaps (a,a+b,a+2b,a+3b), with a,b positive integers. These parametrizations are exact for their full masks: A has rows (T,R,R), (R,T), (L); B has (R,R,R), (T,T), (T). Normalize by the first point t. The positive triples (t,a,b) satisfy t+4a+3b≤X for A and t+4a+6b≤X for B. In integer tuples, their leading coefficients are respectively 1/72 and 1/144. Even b gives an exact bijection from A to B at the same X, and odd b=2c−1 gives a bijection in the parameter bounds to B at X+3. Thus I_A(X)=I_B(X)+I_B(X+3) even at finite X.

**The direction reverses for five prime entries**, with no consecutiveness requirement. If N_A(X),N_B(X) count prime tuples in those two masks, then

    lim N_A(X)/N_B(X)
      = (9/11) ∏_{p≥7 prime} (1−1/((p−2)^2+2))
      ≈ 0.7573.

This is not an asymptotic for consecutive-prime blocks.

## Local colors and calculation

The forms are t+u_i a+v_i b. Their coefficient points (u,v) are
A: (0,0),(1,0),(2,0),(3,1),(4,3);
B: (0,0),(1,0),(2,1),(3,3),(4,6).

Let M_p count triples mod p on which all five forms are units. Direct finite enumeration at p=2,3,5 gives A=(1,4,36), B=(1,8,44). For example one can loop over (a,b) and add p minus the number of distinct values u_i a+v_i b. For p≥7 all coefficient points are distinct, A has exactly one collinear triple (the first three), B has none, and neither has a collinear four-set. Indeed the determinants of the ten triples (ordered lexicographically) are A=(0,1,3,2,6,5,1,3,3,1), B=(1,3,6,3,8,6,1,3,3,1). Intersecting any two zero hyperplanes leaves p points. A's collinear triple leaves p points as well; every other intersection of at least three leaves only the origin. Inclusion–exclusion gives
```
M_p(A)=p³−5p²+9p−5=(p−1)(p²−4p+5),
M_p(B)=p³−5p²+10p−6=(p−1)(p²−4p+6).
```

## Applying the prime theorem

Use [Green–Tao, Linear equations in primes](https://annals.math.princeton.edu/2010/171-3/p08), in its unconditional complexity-at-most-two case. The five linear parts are distinct and nonproportional. For a given form, among the four others choose a pair whose coefficient points are not collinear with the given point, and put the remaining two each in their own class; such a pair exists since the point set is not collinear. These three classes verify complexity at most two. The convex integration domains are precisely the three-dimensional simplices above. The resulting prime counts have leading terms X³/(log X)^5 times their simplex volume and the product of local factors (M_p/p³)/(1−1/p)^5. For unweighting, t≥δX puts every prime argument between δX and X and makes the weight uniformly (log X)^5(1+o(1)). With t≤X^(1/2) there are trivially O(X^(5/2)) tuples. On X^(1/2)<t<δX each prime tuple has weight at least (log X)^5/32; the weighted theorem on t<δX bounds this missing unweighted slice by O(δ X^3/(log X)^5) after taking the limit at fixed δ. Now let δ decrease to zero. Both products converge to positive values, because the general factors are 1+O(p^(−2)) and all exceptional factors are positive. Their ratio cancels the common normalizers. The volume factor 2 cancels the local factor 1/2 at p=3, p=2 gives 1, p=5 gives 9/11, and every later factor is less than 1. At primes through 100000 the product is 0.7573151859573419; the omitted sum of local deficits is less than 0.000011 by comparison with ∑_(n>100000)(n−2)^(-2). In particular the reversal is strict, not a numerical artifact.

The scope is the parameter lattice of nonconsecutive prime tuples. Nothing here provides the law of the intervening primes.
