# The variance-biased #699 cusp has an explicit angle law

Euler's Mellin calculation shows that the bounded short-vector cusp exhausts the wide-square address variance. This makes a new probability law possible: weight each lattice by its squared centered count, then sample its shortest-vector mark. Write Z=zeta(2), rho=2/Z, and use t, kappa and W from the row formula. In the variance-biased limit the joint density is
```
2 t (W(t,kappa)-rho)^2 dt d kappa.
```
The folded angle kappa has an explicit marginal. Put s=log((1+kappa)/(1-kappa)); the s-density is
```
g(s) = 8 [cosh(s) K(0)-K(s)]/sinh²(s),    s>0,
K(s) = (1/pi²) [e^-s (3/4+s/2)
                - sum_{n>=1} e^(-(2n+1)s)/((2n+1)((2n+1)²-1))],
K(0) = log 2/pi².
```
In the kappa coordinate its density diverges as (4/pi²) log(1/kappa) at the axis and tends to 8 log 2/pi² at the diagonal. Thus variance heavily favors near-axis directions, but the angular read is continuous in the interior and does not collapse to the axis.

A separate closed split: **90.475276...% of the variance is consumed by configurations with N_H<=H²**. Precisely the fraction is
```
1 + 2Z - 8/Z + 4/Z².
```
The atom of the scaled count at zero already accounts for 2/Z²=73.915072...%, consistent with the one-address contribution, but the rest below H² accounts for another 16.56 percentage points.

## Retain the dilation ratio before integrating out the energy

The exact total variance and bounded-cusp integral have the same coefficient rho. Using the local cusp pointwise row formula and its Haar Jacobian, the weighted mark converges on every bounded t-window. Equality of the total integrals gives tightness and the stated joint limit.

Set A(x)=sum_{n<=x}(phi(n)/n)(x-n)-x²/(2Z) and f(u)=A(e^u)e^-u. Write the two row offsets as a=t(1-kappa), b=t(1+kappa), so W-rho=4(A(b)-A(a))/(b²-a²). The probability density in (a,b) is consequently 16 (A(b)-A(a))²/(b²-a²)². Put a=e^u, b=e^(u+s); the Jacobian gives
```
g(s)=16 integral_R |e^(s/2)f(u+s)-e^(-s/2)f(u)|² du / (4 sinh²(s)).
```
If K(s)=integral f(u+s) f(u) du, this is the displayed formula.

Euler's integrated-totient Mellin transform and the zeta functional equation give
```
|hat f(tau)|² = tanh(pi tau/2)/(2 pi tau(1+tau²)).
```
Use the elementary partial fraction tanh(pi tau/2)/tau=(4/pi) sum_{n>=0} 1/(tau²+(2n+1)²), and invert each rational term. The n=0 repeated pole gives (1+s)e^-s/2 inside the pi^-2 factor. The remaining e^-s coefficients sum to 1/4, since sum_{n>=1} 1/((2n+1)²-1)=1/4. The other exponentials give exactly the displayed series. At zero, their sum is 3/4-log 2 (split 1/[a(a²-1)] into 1/[2(a-1)]+1/[2(a+1)]-1/a and take odd harmonic sums). The series converges absolutely with its stated limits. Equivalently the spectral tail |hat f(tau)|²~1/(2 pi |tau|³) gives
```
K(0)-K(s) = (s²/(4 pi²)) log(1/s) + O(s²)
```
by splitting the cosine integral at 1 and 1/s. This yields the axial logarithm after the change of variable from s to kappa. At the diagonal use g(s)~16 K(0)e^-s and d kappa/ds~2e^-s.

## Closed lower-side fraction

The cumulative cusp mass below normalized count x in (0,1] is rho U(x), with U(x)=1/x+(1-x)log(1-x)/x² and U(0+)=1/2. Including the atom at zero, integrate the squared deficit (rho-x)² against this measure and divide by the total variance coefficient rho. Integration by parts gives
```
(rho-1)² + 2 rho integral_0^1 U(x) dx - 2 integral_0^1 x U(x) dx.
```
The series U(x)=sum_{k>=0} x^k/[(k+1)(k+2)] gives the two integrals Z-1 and 2-Z by telescoping harmonic differences. Substituting yields the stated fraction. This is a share of the full Haar variance, not a joint assertion about the variance on growing integer-row ensembles.

Archive prompts: Pollock arithmetic-group Plancherel (2742ef0e), the second Riesz-mean phase test (c3bfa60c), and the hyperuniform number-variance escape test (45ed1ca5). They suggested keeping the dilation-ratio mark in the Fourier energy and not identifying a typical fluctuation with the variance-weighted sample.
