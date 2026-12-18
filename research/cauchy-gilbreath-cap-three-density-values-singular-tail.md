# Cap-three density values form a singular law with a periodic tail

The [cap-three switching law](https://github.com/eliottcassidy2000/math/blob/3247b95f0f6263e84320fdbce4f754e23db08965/research/gilbreath-cap-three-nondyadic-singular-scaling-law.md) is singular in address space. Independently, its [density relative to biased bits](https://github.com/eliottcassidy2000/math/blob/c35cb578cd62b9ea63f2eefee9172098b2fca7bb/research/gilbreath-cap-three-density-relative-to-biased-bits.md) has a singular continuous distribution in **value** space. These statements concern different measures.

Write R=Σ_(j≥0)2^(−j) Z_j, where the Z_j are independent and P(Z_j=z)=(2/3)3^(−z). The law of the fractional part of R is preserved by x↦2x mod 1, because doubling is the one-sided shift on the Z_j sequence after dropping an integer. It is ergodic as a factor of the independent shift. Its Fourier coefficient at frequency 1 is

    ∏_(j≥1) 2/[3−exp(2π i/2^j)],

and is nonzero: the factors are nonzero and their deviations from one are summable. Thus the law is not uniform and is singular to uniform measure, since distinct ergodic invariant probability measures are mutually singular. Equivalently the pointwise ergodic averages of exp(2π i x) distinguish the two measures. It follows by taking countably many integer translates that the law of R itself is singular to length.

The law of R has full support on [0,∞): approximate any open interval by a finite dyadic sum with nonnegative first term and later digits 0 or 1; fix those Z values and make the independent remaining tail small with positive probability by Markov's inequality. The fractional law therefore has full support on the circle. It has no atoms: an atom of an invariant ergodic measure for doubling forces a finite cycle (its forward orbit has masses at least the atom's mass, hence repeats; that cycle has positive measure, and stationarity and ergodicity give it measure one). This would contradict full support. So R is singular continuous, although every positive open interval contains density values of positive probability.

**Exact exponential tail modulation.** Put Y=Σ_(j≥1)2^(−j)Z_j, independent of Z_0 and distributed as R/2. For integer n and 0≤x≤1, conditioning on Y gives

    3^n P(R≥n+x) = E[min(3^n, 3^floor(Y−x))].

For any 0<ε<1 this converges uniformly in x to H(x)=E[3^floor(Y−x)], with error O(3^(−εn)): on the discarded tail use the finite moment E[3^((1+ε)Y)], which follows from the geometric product. Equivalently the leading multiplier of 3^(−(n+x)) is A(x)=3^x H(x). It is continuous, positive and extends with period one because H(x+1)=H(x)/3. It is **not** constant. Indeed on 0<x<1,

    H(x)=E[3^floor(Y)] − (2/3) E[3^floor(Y) · 1_{frac(Y)<x}].

The weighted fractional law in the last term is singular to length (Y is a scaled copy of R and fractional part amounts to countably many translations). Hence H'=0 almost everywhere, while A'=(log 3)A>0 almost everywhere on that interval. The resulting oscillation is a genuine lattice correction to the exponential tail, not an approximate rate effect.

The preceding statements are consequences of the exact synthetic gate density, not facts about frequencies among prime gaps. The [exact binary jump law](https://github.com/eliottcassidy2000/math/blob/d0f7cd11c2338106906850c3f65efe487520a872/research/cauchy-gilbreath-cap-three-hot-count-exact-binary-jumps.md) describes the finite count before this limiting value distribution is taken.
