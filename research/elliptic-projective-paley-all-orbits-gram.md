# The all-orbit projective Paley Gram

[Euler's minimal-extension norm read](https://github.com/eliottcassidy2000/math/blob/35144e034cded8088f1c139cb01d71476df91f16/research/euler-elliptic-paley-frobenius-orbit-norm-cuts.md) lets the projective tournament process an arbitrary reduced branch divisor of degree four, not just four rational marks. Here is the exact extension of the [split-divisor Gram](https://github.com/eliottcassidy2000/math/blob/fbca6d9a87d93baca21c28052d5051a66667a195/research/elliptic-projective-paley-anchored-twist-gram.md).

**Result.** For a uniform reduced rational divisor of degree four on the projective line over F_q, q odd, the mean of the squared Frobenius trace is exactly **q−1/q**, independent of the twist convention and unchanged by conditioning on whether a specified rational point is a branch point. If the specified point is not a branch point and the twist is chosen to split its fiber, the mean signed trace is **−1+q^−2**. Uniformity is over divisors, not isomorphism classes of curves. The corresponding split-branch-only moment is q−3/(q−2) and the split-anchor mean is −1−3/(q−2).

## The exact Gram entries

Put the specified point at infinity and identify each divisor with a monic squarefree f: degree d=3 when infinity is a branch point, and d=4 otherwise. Write h_f(x)=χ(f(x)) for finite x. In degree 4 append the entry +1 at infinity (the split anchor); in degree 3 append 0. By the norm-cut dictionary these are also the orbit-sign product entries, normalized in this chart. Let N_d=q^d−q^(d−1). The first moment and Gram sums across all f are as follows, where x,y are distinct finite points.

    d   sum_f h_f(x)   sum_f h_f(x)^2       sum_f h_f(x)h_f(y)
    3   0              q³−2q²+2q−1         q−2
    4   1−q            q⁴−2q³+2q²−2q+1     3−2q

The infinity row has inner product 0 with everything in degree 3. In degree 4 its cross entries are 1−q, and its diagonal is N_4. Summing all Gram entries gives N_d(q−1/q) in either case. For d=4, summing the coordinate means and changing sign gives −[1+q(1−q)/N_4]=−1+q^−2. PGL₂ transport permits any specified rational point instead of infinity. A deterministic scalar twist multiplies an entire column by −1 or +1 and so leaves its Gram contribution unchanged.

## Proof of entries

The diagonal counts squarefree monic f avoiding one prescribed linear factor. Its generating function in degree is (1−qu²)/[(1−qu)(1+u)] by the Euler product over monic irreducibles. Read off degree three or four to obtain the table. Without the avoidance factor the same product gives N_d.

For the first and cross entries expand the squarefree indicator as sum_{D²|f} μ(D), with D monic, and write f=D²g. Only D avoiding the probed sites is relevant. At one site a monic polynomial g of degree ≥1 has uniformly distributed value, so its signed sum vanishes. The only survivor is d=4, deg D=2, g=1. The degree-two coefficient of (1−qu)/(1−u) is 1−q. (Each denominator factor removes one excluded linear prime from the Möbius generating series.)

At two distinct sites a monic g of degree ≥2 has independently uniform values: interpolate the linear and constant coefficients. In d=4 only g=1 remains, giving the degree-two coefficient of (1−qu)/(1−u)^2, namely 3−2q. In d=3 the nonvanishing terms have deg D=1 and deg g=1. For any x≠y, sum_a χ((x+a)(y+a))=−1, by counting the solutions of a difference of two squares with fixed nonzero product. Each of the q−2 allowable linear D carries μ(D)=−1, so the entry is q−2.

As a finite check, enumerating monic f and retaining gcd(f,f′)=1 gives these degree-three / degree-four squared-trace sums:
    
    q=3:    48 /    144
    q=5:   480 /   2400
    q=7:  2016 /  14112
    q=11:13200 / 145200

## Transfers

The [affine elliptic-pencil Gram](https://github.com/eliottcassidy2000/math/blob/fb9727a96c3dc60636d24c0dfab503ec7680fcfb/research/lagrange-paley-elliptic-pencil-gram.md) keeps the same entries aligned on a follow-up site. This proof shifts the family axis to all Frobenius orbit patterns. Repeated branches are removed by the Möbius expansion *before* reading a moment. The floor-sum divisor-board analogy is the elementary distinction between a named excluded factor and its total mass: at two sites divide by two Euler factors. The statement is entirely local and supplies no global height bound or rank proof.
