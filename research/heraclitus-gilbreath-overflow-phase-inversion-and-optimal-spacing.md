# Recover the log-scale phase law from the overflow, and optimally space finitely many phases

The [explicit dyadic ripple](https://github.com/eliottcassidy2000/math/blob/5d7ebe1b951c126599dc654496a352cfb1a69528/research/gilbreath-explicit-dyadic-quadratic-price-oscillation.md) uses long ordinary regenerative cycles made from complete square waves, with amplitude m, length B_m=2m^4, and probability d/(m B_m) on dyadic amplitudes. Here the log-amplitude measure can have any phase distribution, and the leading excess determines that measure uniquely.

Fix a log period h>0. Let μ be a nonzero finite positive measure of amplitude phases on R/hZ and μ_per its periodic extension to the line. Write u=log(2x) for log wall. Define the continuous periodic excess profile
```
C(u) = ∫ K(v−u) dμ_per(v)
K(z) = (e^(−z) − e^(−2z))/2 for z≥0, and 0 otherwise.
```
Here C is the overflow charge x E O_x, before the constant multiplier 1/(2 E B) and before adding the Brownian baseline v/4 from the [same-scale bias theorem](https://github.com/eliottcassidy2000/abstract-structures/blob/2ad32300c3586fc6c4c21d25793e47cc3d6ebc06/abstract-concepts/gilbreath-regenerative-oscillating-price-bias.md).

**Realization with integer lengths.** For each sufficiently high period j, send phase s∈[0,h) to m=ceil(exp(jh+s)), and assign probability dμ(s)/(m B_m) to the ordinary cycle there, combining coincident integer amplitudes. Put the leftover probability on singleton fair signs, choosing the first period late enough that it is positive. Ordinary cycle length has finite expectation because length-weighted mass in a period is O(exp(−jh)); the ordinary squared maximum is integrable because its probability-weighted mass is O(exp(−3jh)). The base is the same singleton-sign base as in the cited square-wave example. There is no change in the mixing or integrability mechanism. The exact per-cycle formula gives x E O_x=C(log(2x))+O(1/x) for fixed phase law and period. In detail, the startup and middle-regime corrections cost O(x²) times the ordinary probability of m>x, which is O(x^−5). For the main term, integer rounding shifts log m by O(1/x) wherever either kernel is nonzero, since those terms have e^v≥2x−1. K is continuous and locally Lipschitz at its cutoff, and its derivative away from the cutoff decays as e^−z. Summing the rounding errors against bounded mass per period therefore costs O(1/x) uniformly in phase.

**Invert the profile.** For D=d/du in distributions,
```
(D−1)(D−2) C = μ_per/2.
```
For a single atom, both exponentials solve the homogeneous equation on the left of its phase, and the profile is zero on the right. The value is continuous at its phase and the derivative jumps upward by half the atom mass. Integrating this identity gives mean C=μ(R/hZ)/(4h). The Fourier multipliers relative to the periodic measure are 1/[2(1−iω)(2−iω)] for ω=2πk/h and are never zero. In particular the excess is constant exactly when the log-scale measure is uniform. Conversely, any real continuous periodic profile with (D−1)(D−2) C a nonnegative measure can be realized by the construction (take twice that measure on a period); the homogeneous operator has no periodic kernel.

**Sharp finite-phase optimization.** Among all nonzero laws supported on at most k phases, the smallest possible ratio max C/min C is
```
cosh²(h/(2k)),
```
attained exactly by k equally spaced phases with equal masses, up to rotating the period or rescaling the whole mass. Indeed C is strictly positive since there is a future copy of every nonzero phase. There is a gap of length g≥h/k between phases. In that gap C=Ae^u−Be^(2u). Write z=e^(u−u_left) and R=e^g. The endpoint values are ≥m=min C. Since C/z is affine in z, it is bounded below by the corresponding interpolation with both endpoint values replaced by m. Equivalently C≥m[(R+1)z−z²]/R. At z=(R+1)/2 this gives max C/min C≥(R+1)²/(4R)=cosh²(g/2). Equality forces all gaps to be h/k and each endpoint value to be m. Then the derivative jump computed from those common arcs forces equal masses. Conversely equal spacing and weights make C periodic on h/k, giving equal endpoints and the stated ratio from the same quadratic.

For h=log 2 and k=1 this gives 9/8, matching (3/8)/(1/3). Two optimally interlaced grids instead give (3+2√2)/(4√2), about 1.03033. The unavoidable relative excess ripple with k phases falls as h²/(4k²) to first order. This is a statement about the measured rare-cycle excess in a controlled mixing tape, not the total coefficient before subtracting its Brownian baseline, and not a theorem about actual prime gaps. It is a complementary mechanism to [the fixed log-window twin-count test](https://github.com/eliottcassidy2000/math/blob/d85ab97d08f86b4c85351f5dfd9cce938c984d8a/research/heraclitus-twin-triangle-deficit-two-log-windows-pell-recovery.md): fixed log windows can have blind harmonics; the overflow kernel has none, but differentiating twice to recover the phase law amplifies the high harmonics.
