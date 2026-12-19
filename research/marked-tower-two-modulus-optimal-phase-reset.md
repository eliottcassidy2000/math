# Two arity residues can reset sooner than their least common multiple

Take the [labelled two-stage tower phase law](https://github.com/eliottcassidy2000/math/blob/2f39c347b85608a2a591544521e1ac24d9f05968/research/riemann-marked-tower-labelled-conditioning-and-arity-phase.md), and its [one-period and parity window results](https://github.com/eliottcassidy2000/math/blob/a35a5da74cbe263823350c083c5bfb6fd8c7dfb9/research/marked-tower-labelled-arity-parity-anti-period.md#shortest-contiguous-window-that-resets-both-levels). The change of size is measured in phase units, e log(n/N). Allow a nonnegative profile of size-sampling weights on this coordinate, with log-size weight understood *after* the two-stage conditioning weight R/n. Say a profile resets modulus q if the limiting raw two-stage rate is phase-independent and the arity modulo q is uniform after conditioning on two stages, for every terminal phase.

For two moduli p and q, to reset both **marginal residue laws** the smallest support span is

    D_min = p + q − gcd(p,q).

A nonnegative, piecewise-constant profile attains it. A constant profile on one interval instead needs length lcm(p,q), and the minimum for resetting the **joint** pair of residues is also lcm(p,q), even with arbitrary profiles.

## Fourier reduction

With f(x)=exp(2x−e^x), the raw limiting rate for arity r mod q is a constant times the period-q function Σ_k f(s−r−kq). At integer frequency m on that circle its coefficient is q^(-1) exp(−2πimr/q) Γ(2−2πim/q). All coefficients are nonzero. Averaging over the log-size profile μ multiplies each coefficient by the corresponding Fourier coefficient of its pushforward modulo q. Thus the reset condition is exactly uniformity of μ modulo q. Conversely uniform pushforward makes every raw residue rate identical and constant; it also yields the continuous centered displacement law independently of the reset residue, by integrating the phase sum with a test of the displacement inserted. For the joint pair a compatible pair is just one residue modulo lcm(p,q), giving the analogous single-modulus criterion. A contiguous constant density has uniform pushforward iff its length is a multiple of the modulus.

## The shortest profile for two marginals

Rescale by g=gcd(p,q) and write coprime P=p/g and Q=q/g. Up to translation, suppose the law is supported on [0,D] in the rescaled coordinates. If its marginals mod P and mod Q are uniform, its fractional part u mod 1 is uniform. Disintegrate over that fractional part. For almost every u the conditional weights on the points u+j have uniform residue marginals mod P and Q, by the uniform densities on the two modular intervals. Write their finite polynomial as Σ_j w_j z^j, shifting the smallest available integer to zero. It vanishes at every nontrivial Pth root and every nontrivial Qth root. Since P and Q are coprime, there are P+Q−2 distinct such roots, so the integer indices in its support must span at least P+Q−2. If D<P+Q−1, a positive measure of fractional fibers has fewer than P+Q−1 available integers, a contradiction. This lower bound even allows signed weights with uniform nonzero marginals, provided they have finite total variation (the positive case is enough for sampling).

At equality take the sum of three independent variables: a uniform variable on [0,1], a uniform integer in {0,…,P−1}, and a uniform integer in {0,…,Q−1}. The first and second sum to a uniform variable mod P, and the first and third do the same mod Q. Adding the leftover independent variable preserves each marginal. Its support span is P+Q−1; undoing the rescaling gives p+q−g. The fiber polynomial argument also shows uniqueness at minimum up to translation: almost every fiber must have the minimum degree polynomial, proportional to (1+…+z^(P−1))(1+…+z^(Q−1)), with proportionality fixed by total weight one.

For p=2 and q=3, the optimal phase density on four units is proportional to 1,2,2,1 on successive unit intervals. Thus about 77.0% of the top sizes suffices with the appropriate weighting (1−exp(−4/e)), versus about 89.0% for a flat interval that resets mod 6 as well (1−exp(−6/e)). The saving comes from asking only for equal marginals; the joint pair retains phase information.

## Five simultaneous marginals: positivity can cost an extra interval

More generally, for integer moduli q₁,…,q_k, put C(z)=lcm_i(1+z+…+z^(q_i−1)), monic. The optimum span is exactly 1 plus the minimum degree of a nonzero *coefficientwise nonnegative* real multiple of C. For the lower bound use the conditional polynomial on each fractional phase fiber, as above: a span less than 1 plus the minimum degree leaves a positive measure of fibers with too few slots. For the upper bound take the nonnegative coefficients of a least-degree multiple as masses at consecutive integer sites and add an independent Uniform[0,1] phase. The roots guarantee the required modular marginals. A feasible multiple always exists, e.g. the geometric sum for the joint modulus. Mere root counting suffices at the minimum degree only when C itself has nonnegative coefficients.

For the moduli 6,10,14,15,21 this matters. The distinct orders forced are 2,3,5,7,6,10,14,15,21, so deg C=45. Its coefficient of z is 4−5=−1: each prime-order factor contributes +1 and each product of two distinct primes contributes −1. No positive profile can have span 46. But an explicit positive multiple is

    (1+z)C(z) = (1+z²+z⁴)(1+z⁵)(1+z⁷)
               (1+z³+z⁶+z⁹+z¹²)
               (1+z³+z⁶+z⁹+z¹²+z¹⁵+z¹⁸).

This follows from the cyclotomic factorization of each geometric sum, or by pairing the factors Φ₅Φ₁₅ and Φ₇Φ₂₁ and then using Φ₆=1−z+z². The degree is 46, so **47 phase units** is exact. A joint reset would instead use 210. The negative coefficient is the new obstruction compared with the two-modulus case: this is a positive sampling design, not just a linear mask.
