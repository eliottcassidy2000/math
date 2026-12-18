# Real moment optima and the all-power phase obstruction

The [simultaneous integer-power optimum](https://github.com/eliottcassidy2000/math/blob/6719de9db5c3ad27153bc9839e25f487cd116db3/research/gilbreath-nested-deadlines-simultaneous-power-optima.md) holds for every real r≥2. Additionally the [square-summable bias obstruction](https://github.com/eliottcassidy2000/math/blob/e31d7079533c55a5806a29f949ebc2c8e4cb6d10/research/riemann-gilbreath-nested-deadlines-square-summable-bias-obstruction.md) holds at *every* real power r>1, even if one chooses a particular power to hide the phase. Neither extension invokes an arithmetic prime-gap model.

## Real exponents r≥2

Write p=e^x/(2 cosh x), q=e^(−x)/(2 cosh x), x≥0. The normalized power decrease is

    (1−p^r−q^r)/(4pq)^(r/2) = cosh^r(x)−2^(1−r) cosh(rx).

It is nondecreasing in x for every real r≥2. On differentiating and putting t=e^(−2x), the assertion is exactly

    (1+t)^(r−1)(1−t) ≥ 1−t^r,  0<t<1.

The logarithm of the left side over the right side vanishes at r=2. Its r-derivative is log(1+t)+t^r log(t)/(1−t^r), increasing in r. At r=2 the derivative is nonnegative: −t log t≤1−t implies −t² log t/(1−t²)≤t/(1+t)≤log(1+t). This proves the assertion.

At x=0 the normalized decrease is 1−2^(1−r). Thus the inequality needed in the entropy lower bound holds with the exact same constant for all real r≥2, via h(p)≤2 sqrt(pq) log 2. The Hölder proof and the uniform overshoot attainment require no integer exponent. Therefore the exact universal limsup lower bound, attained by the same depth-biased schedule, is

    (1−2^(1−r))/((r−1)(log 2)^r), 2≤r<∞.

## No power r>1 hides a residual circular phase

For infinitely many square-summable nonzero biases let nu be the continuous nonuniform phase law supplied by the square-summable obstruction proof. For phase x set U=(Z−x) mod h and write s=r−1>0, A(x)=E e^U, B(x)=E e^(−s U), and c=1−e^(−s h)>0. Along thresholds of phase x the normalized r-cost tends to A(x)^s B(x). Across an increment of phase, the sawtooth kernels give

    dA = −A dx + nu(dx),
    dB = s B dx − c nu(dx),
    d(A^s B) = A^(s−1)(s B−c A) nu(dx).

The last equality uses the product and chain rules for continuous bounded-variation functions, with A>0. If the cost were constant, B/A=c/s on the support of nu. Any complementary arc would give B/A strictly growing at rate r times itself, incompatible with equal boundary values. Thus the support would be the whole circle, and the same equality everywhere forces dA=0 and nu=A dx. This contradicts nonuniformity. The argument actually shows that a continuous phase distribution gives a constant profile for any one real power r>1 *if and only if* the phase distribution is uniform.

If only finitely many biases are nonzero, use a tied batch of normalized total length M>0 from the linked proof. Splitting a fraction v of it changes the ratio to

    (A+Mv)^s (B−c Mv).

Its logarithmic derivative cannot vanish identically: the numerator after combining fractions is M[s B−c A−(s+1)cMv], with nonzero slope. All fractions are again asymptotically available. Thus the r-cost oscillates for every r>1 in this case too. The universal lower constant for 1<r<2 is not claimed here.
