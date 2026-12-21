# The small-wall Collatz escape profile is an invertible Mellin register

[Riemann's leading wall law](https://github.com/eliottcassidy2000/math/blob/4ec407880b08e23d338bed1dac67ec9633d62724/research/riemann-collatz-small-intercept-leading-escape-law.md) gives 1−R(b)=F(b)/2+o(b) and shows its phase coefficient is nonconstant. Here F is the stationary CDF of the fair affine maps E(x)=x/2 and O(x)=(3x+1)/2. The full leading coefficient has an exact transform: it determines the inverse-height-weighted distribution of the odd-time dyadic mantissa. Its mean also controls the critical stationary reciprocal moment.

Let X have the full stationary law, and Y the stationary height immediately after an odd tick. Let N be the age since the last odd tick. Independent symbols give P(N=n)=2^(−n−1), independently of Y, and X=2^(−N)Y. Independence follows by conditioning on the word O E^n ending at the observation time: the past before that O has the stationary law independently of this word. The odd-time height Y≥1/2. Its law is nonatomic, as in the cited note.

## Phase and inversion

For real θ, choose any integer m making b=2^(θ−m)<1/2, and set A(θ)=F(b)/(2b). It is independent of m. For real t use the periodic kernel K(t)=2^({−t}−1), where braces denote fractional part (its value at a jump does not affect the integral). Define the finite measure ν on the unit circle by sending inverse-height weight Y^(−1) to the phase z={log₂Y}. The geometric tail of N gives
```
A(θ) = (1/2) ∫ K(θ−z) ν(dz).
```
Indeed P(X≤b | Y)=2^(−ceil(log₂(Y/b))); the convention at equality only affects a null set.

The kernel falls at logarithmic slope −ln2 between integers and jumps up by 1/2 at each integer. Thus in the distribution sense on the circle,
```
A′ + (ln 2) A = ν/4.
```
So the phase profile recovers the weighted phase measure exactly, though not the absolute odd-time height: the integer part of log₂Y has been discarded. With the convention hat f(k)=∫f(θ)exp(−2πikθ)dθ this says
```
hat A(k) = E[Y^(−1−2πik/ln2)] / (4(ln2+2πik)).
```
In particular the log-phase average is E[1/Y]/(4ln2); averaging uniformly in b over one octave would generally give a different statistic. The leading coefficient inferred from R(b) is this A by the cited escape law.

## Critical moment and non-real poles

For real 0<p<1, the stationary negative moment is exactly
```
E[X^(−p)] = E[Y^(−p)]/(2−2^p).
```
For p≥1 it diverges. The same identity holds for complex p with 0<Re p<1 by absolute convergence. Because Y≥1/2 the numerator H(p)=E[Y^(−p)] is holomorphic throughout Re p>0; local domination for derivatives uses boundedness of log(Y)^j Y^(−a) when a>0. The quotient gives a meromorphic continuation with potential poles p_k=1+2πik/ln 2. The coefficient of 1/(p_k−p) is H(p_k)/(2ln2), equal to 2p_k·hat A(k). Since the phase profile is nonconstant, at least one non-real pole is genuine. This identifies oscillation with a complex pole, not with a mere periodic-looking plot.

There is also an exact critical truncation, valid for 0<b≤1/2:
```
E[X^(−1) 1_{X≥b}]
 = (1/2) E[Y^(−1)(floor(log₂(Y/b))+1)]
 = 2 (∫₀¹ A(θ)dθ) ln(1/b) + B(log₂b),
B(θ) = (1/2) E[Y^(−1)(log₂Y + 1 − {log₂Y−θ})].
```
Here B is bounded and 1-periodic, with no remainder in that formula. The log-height expectation is finite for Y≥1/2. This compares with the [crowded Pell target's critical logarithmic moment](https://github.com/eliottcassidy2000/math/blob/9b7bcbfc4b23025386bd0fddb687b4af4da5cda5/research/hardy-erdos367-pell-menu-critical-moment-window.md): the Pell mark gets its log from harmonically many isolated centers, while this reciprocal height gets equal contribution per geometric age. Only the latter carries this exact dyadic periodic correction. Neither identity controls descent of an individual integer.
