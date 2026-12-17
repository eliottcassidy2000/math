# The bounded Frobenius count gives a ninth-power cutoff

Under exactly the counting-bound hypothesis used in the source implication, the witness there exists by T^9 in place of T^24, where T=[L:Q]+log|disc L|+log r+2. This is a replacement for the elementary extraction argument, not for the analytic input, and is not a Lean patch or a reconstruction of the absolute shtuka.

## Source ledger

The original [P.M45190:60–90](https://github.com/Deicyde/alpoge-dec14/blob/97456339ecfa53d170bb67810b5134415d4f9598/Arithmetic/project-zilber-pink/src/P/M45190.lean#L60-L90) defines the lower logarithmic-integral comparison (w118982), density-times-group-order bound (w048952), and starts the excluded count (v708517). [Lines 96–130](https://github.com/Deicyde/alpoge-dec14/blob/97456339ecfa53d170bb67810b5134415d4f9598/Arithmetic/project-zilber-pink/src/P/M45190.lean#L96-L130) place every excluded prime ideal over a rational prime dividing r or floor(u)!, where x=u²; the ideal norm product bounds that count. [Lines 132–153](https://github.com/Deicyde/alpoge-dec14/blob/97456339ecfa53d170bb67810b5134415d4f9598/Arithmetic/project-zilber-pink/src/P/M45190.lean#L132-L153) contain the scalar inequality v952775, and [155–208](https://github.com/Deicyde/alpoge-dec14/blob/97456339ecfa53d170bb67810b5134415d4f9598/Arithmetic/project-zilber-pink/src/P/M45190.lean#L155-L208) combine those steps in w418043 under v648205.w713539 2. The published [reading edition](https://github.com/1337isnot1337/alpoge-lean-deobfuscated/blob/42c14b6b850563f3ebbe22978c8aaa9965999cd9/Guides/ZilberPinkHeights.md) explains this edge in [#1048](https://github.com/1337isnot1337/alpoge-lean-deobfuscated/commit/0decf2873e57148025cfd077b51dd1dd5e9254ce), with the same T^24. The new count below has not been substituted into w418043 in Lean.

## Work with the support of the excluded primes

Write n=[L:Q], d=log|disc L|, a=log r, m=[L:K]. If there is no desired witness of norm at most x, every counted prime ideal of K lies over either a rational prime dividing r (prime norm case) or a rational prime p≤√x (non-prime norm case, since its norm is p^f with f≥2). Each rational prime has at most [K:Q] prime ideals above it, regardless of ramification, by Σ e_i f_i=[K:Q]. Using ω(r)≤2a and π(u)≤(u+1)/2 for u≥2 (only 2 and the odd integers ≥3), the count c obeys

    m c ≤ n(2a+(u+1)/2).

In particular the upper bound charges the number of rational primes, not the logarithm of their factorial.

## A ninth power suffices

Take T≥5, x=T^9, u=√x=T^(9/2), and λ=log T. The original error before the density factor is E=2u(d+n log x). The sum to beat is at most

    n(2a+(u+1)/2)+E
      = u[(18λ+1/2)n+2d] + 2na+n/2
      ≤ u(T−2)(18λ+1).

Indeed 18λ+1/2≥2, n+d+a=T−2, and 2na+n/2≤(T−2)(2(T−2)+1/2)≤u(T−2)/2. For the last step use u≥T² and T²/2≥2T−7/2.

Multiply by log x and divide by x. The resulting upper bound is (162λ²+9λ)(T−2)/T^(9/2). Since log T/T decreases for T≥5, λ≤(13/8)(T/5). Also (T−2)/T^(5/2) decreases there: its derivative has the sign of 5−3T/2. Hence our bound is at most

    3[162(13/8)² + 9(13/8)] / 5^(9/2) < 84942/88000 < 1−2/5^9.

Here log 5<13/8 follows from the exponential series through degree 5 (partial sum 19839493/3932160>5), and √5>11/5 gives the strict rational bound. Thus the sum to beat is strictly below (x−2)/log x ≤ Li(x). As in the source, the lower count δ(Li(x)−E)≤c and δm≥1 then contradict the excluded count.

For 3≤T<5, necessarily L=Q. Degree at least 3 gives T≥5 directly. In degree two the integral quadratic discriminant is non-square and 0 or 1 modulo 4, hence has absolute value at least 3, giving T≥4+log 3>5. When L=K=Q, r<exp(2)<8 and some prime among 2,3,5 avoids r; its Frobenius is the required identity and its norm already lies below T^9. This also handles the degenerate conjugacy class and r=1 without a prime-count inequality.

The same field tower, avoidance condition, and Frobenius condition are preserved. The exponent 9 is a proved sufficient cutoff here, not a claim of optimality. Neither the analytic premise nor any claimed conjecture in a downstream proof has been independently established by this improvement.
