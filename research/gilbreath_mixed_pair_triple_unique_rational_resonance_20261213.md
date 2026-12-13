# The mixed pair/triple rejection law has one rational Fourier resonance

This uses [Shannon's two-peak interference formula](https://github.com/eliottcassidy2000/math/commit/27ed5f988f701d703daa2f3431451e8187d81ffb)
and [the equal-triple limit](https://github.com/eliottcassidy2000/math/commit/b9c850cfbc2387a69e086339a1af1098de640e82).
Here the readout is the XOR of disjoint AND blocks of two and
three independent fair bits. It can be a mixed continuation
of separately marked bands; a single literal uniform Lucas
band need not have mixed block lengths. The rejection in
question is the unrestricted optimal Hamming-shell rejection.

Let P=(1+2z−z²)/4 and T=(1+3z+3z²−z³)/8.
For a fixed positive rational ratio k/m of triple to pair
counts (in lowest terms), and a repetition factor r, the
optimal rejection is the coefficient absolute sum of
(P^m T^k)^r. There are exactly two nondegenerate maxima of
its basic block on the unit circle, at ±θ in (−π/2,π/2).
With x=cos θ the peak is the unique solution in (0,1) of

    3k(1−x²)(2−x²) = m x(5+6x−2x³).

More sharply, θ/π is rational **if and only if
k/m=62/63**, in which case θ=π/3. At that one ratio the
peak phase itself is irrational modulo π. The rejection
normalized by the peak exponential therefore has a genuine
nonconstant interval of subsequential limits, not an even/odd
split or a constant limit. At every other positive rational
ratio the ordinary two-peak formula has one leading constant.

## Locate and classify the peak

On the unit circle the squared moduli of P and T are
respectively (2−x²)/4 and (5+6x−2x³)/16. Negative x is
dominated by positive x of equal magnitude. On [0,1] the
log derivative, up to an overall constant, is the
difference of the strictly decreasing function
6k(1−x²)/(5+6x−2x³) and the strictly increasing function
2m x/(2−x²). It is positive at zero and negative at one;
this proves uniqueness and a strictly quadratic decay of
the log modulus at both peaks. The rejection exponential
base is exactly |P(e^(iθ))|^m |T(e^(iθ))|^k, by the
supremum lower bound and Cauchy–Schwarz/Parseval upper bound
for the coefficient absolute sum.

For a rational angle write y=2x=ζ+ζ⁻¹ with ζ of order h.
The ratio k/m is N(y)/D(y), where

    N(y)=40y+24y²−2y⁴,   D(y)=96−36y²+3y⁴.

Its positive rational value imposes a nonzero quartic
equation, so φ(h)≤8. Enumerate using primes 2,3,5,7
(their totient factors must divide a number at most eight).
Orders 1,2,3,4 have no peak with 0<θ<π/2. Orders
9,14,15,16,20,24,30 have two distinct conjugate cosines
in (0,1), which cannot both solve the unique peak equation.
The positive primitive exponent pairs are respectively
(1,2), (1,3), (1,2), (1,3), (1,3), (1,5), (1,7).
For the remaining orders, the following exact remainders
are in ascending powers of y modulo its minimal polynomial:

| h | minimal polynomial in y | remainder N | remainder D |
|---|---|---|---|
| 5 | y²+y−1 | (20,22) | (66,27) |
| 6 | y−1 | 62 | 63 |
| 7 | y³+y²−2y−1 | (2,42,18) | (93,−3,−27) |
| 8 | y²−2 | (40,40) | (36,0) |
| 10 | y²−y−1 | (20,58) | (66,−27) |
| 12 | y²−3 | (54,40) | (15,0) |
| 18 | y³−3y−1 | (0,38,18) | (96,3,−27) |

Only the h=6 remainders are proportional. All computations
can be made just by substituting the indicated monic relation
into y⁴. Thus the peak at π/3 has the unique ratio asserted.

## Irrational phase at the rational peak

Put δ=√(−3) and Q=P^63 T^62. At ζ=e^(iπ/3),

    P(ζ)=(5+δ)/8, T(ζ)=(2+3δ)/8.

The principal ideals (2+3δ) and (2−3δ) are distinct
prime ideals over 31: their norms are 31 and their difference
has norm 108. At the former prime the valuation of
Q(ζ)/conj(Q(ζ)) is 62, since 5+δ has norm 28.
Therefore this ratio is not a root of unity. Writing
Q(ζ)/|Q(ζ)|=exp(iα), α/π is irrational. The exact exponential
base per mixed block is (sqrt(7)/4)^63 (sqrt(31)/8)^62.

At θ=π/3, the general Gaussian formula gives the profile
F(η)=(2/3) Σ_(j=0)^2 ∫|Re(e^(i(η−jπ/3)) G(u))|du,
where G(u)=(2π w)^(-1/2) exp(−u²/(2w)) and Re w>0.
The first Fourier harmonic that survives the three residue
classes is frequency 6. It is nonzero: the frequency-six
coefficient of |cos| is nonzero, and the remaining integral
of |G(u)| exp(6i arg G(u)) is a complex Gaussian integral with
strictly positive real decay, hence nonzero. Thus F is
continuous and nonconstant. The offsets rα modulo π are
dense, so the normalized rejection has the full interval
[min F,max F] of subsequential limits by the cited formula.
This is a prefactor effect beyond the common exponential
base and is separate from the original online AMM deadline.
