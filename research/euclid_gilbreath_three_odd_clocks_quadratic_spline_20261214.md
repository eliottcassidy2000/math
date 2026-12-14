# Three odd clocks: sharp quadratic-drift surcharge by two seams

Following [the repeated-root depth test](https://github.com/eliottcassidy2000/math/commit/6393f0ad4e8055e53f2481d1bbb35811fc6af684), the proposed quadratic example admits the matching construction. For any fixed positive odd a,b,c, impose B(E)x≥m on a nonnegative integer periodic tape, with B(z)=(1+z^a)(1+z^b)(1+z^c) and E shifting forward. If subset sums coincide, count coefficients with multiplicity; in particular (a,b,c)=(1,3,9) is binary. Let ρ(m) be the infimum of mean marks. Then

    ρ(m) − m/8 = Θ(m^(−1/2))    for m odd,
              = Θ(m^(−1))      for m=2 mod 4,
              = 0              for m=0 mod 4.

This is for the raw periodic multicover, not actual primes or a numerical fit.

## Upper bounds: turn the acceleration, not the tape

Write x_i=(m+(−1)^i y_i)/8. Ask for y_i≡(−1)^(i+1)m (mod 8) and |y_i|≤m. Then

    8(B(E)x−m)_i = (−1)^i ((1−E^a)(1−E^b)(1−E^c)y)_i.

With Δ=E−1, this operator is −Q(E)Δ³, with Q=sum-of-powers factors of lengths a,b,c. A bounded number of bounded third differences therefore make only a bounded number of bounded defects, uniformly in the period. Patch a negative defect at i by raising x_i by its absolute deficit (coefficient of z⁰ is 1); positivity means no new defect elsewhere. Summed slack of the original tape controls its excess mean via Σ(Bx−m)=8Σx−m·period; the correction adds only O(1) in total.

For odd m choose L≡−m (mod 4) with L≤sqrt(m)/3 and L within four of that endpoint. Take y₀ to be any residue representative of −m of absolute value at most 7. Take Δy₀=−2L; set Δ²y_i=+4 for i=0,…,L−1 and −4 for i=L,…,2L−1. The slope returns after 2L; its sum over this period is zero (the rise and fall average to zero), so y is 2L-periodic. The initial residues y₀≡−m, y₁≡m and the common second difference 4 modulo 8 force the required alternating residue everywhere. The slope never exceeds 2L in magnitude, so |y_i|≤7+4L²≤m for large m. Exactly two third differences are nonzero, both of magnitude 8. The patched period thus has excess O(1/L)=O(m^−1/2).

For m≡2 (mod 4), instead choose L proportional to m with 7+4L≤m. Take y₀≡−m as before, use slope +4 for L steps and −4 for L steps. Both slopes are 2m mod 8, so integrality holds. There are two slope jumps; Δ³y is still supported at a bounded number of sites with bounded values. For 4|m, take y constant congruent to −m (mod 8) with |y|≤m. This gives exact counting.

## Lower bounds: odd-stride finite differences

Let s=lcm(a,b,c), which is odd. Each factor 1−E^a etc. divides 1−E^s; the corresponding product quotients have fixed finite spans. On a zero-slack interval, after discarding only a bounded end collar, (1−E^s)^3y=0. Also x_i≤m on the interval (x_i is one of the nonnegative summands), so |y_i|≤7m. Each s-spaced progression in the trimmed interval is a quadratic polynomial in its index. For odd m its second difference is congruent to 4 mod 8 from the alternating residues, hence has magnitude at least 4. On a progression H steps either side of a midpoint, the second centered difference has magnitude ≥4H² and is bounded by 28m. Thus no zero-slack run exceeds O(sqrt(m)). For m≡2 mod 4, the first difference on such a progression is always 4 mod 8; as a linear function of the progression index it changes sign at most once. Its magnitude is at least 4, so one of the monotone value segments limits the progression length to O(m). Positive integer slack must occur at least once in every interval of the respective length, and its mean divided by 8 is the excess. This also rules out a fully zero-slack periodic tape in either forbidden class.

The mechanism is an integral periodic spline with a bounded patch, not truncation and repetition of an arbitrary exact quadratic segment: truncation can create seam deficits growing with m. Exact tests for (1,3,9) through m=1,000,001 found at most ten negative starts on the unpatched period in the tested large odd examples, consistent with the proof's constant seam bound (not required for the asymptotic).
