# Large Cayley scale reads the Möbius atoms, with an Airy front

Hadamard's variable Cayley scale compresses the Laguerre packets and any offending zero's coefficient growth together. There is an exact underlying time chart: at large scale a, after retaining the alternating sign of the coefficient, index k/a approaches the atom time (log n)/2. This is unconditional and does not give square-root cancellation of the atoms.

Let D(s)=1/L(s,chi) (including zeta), a>1/2, and let b_(a,k) be the Taylor coefficients of D(1/2+a(1+w)/(1-w)) about w=0. Put
```
nu_a = sum_{k>=0} (-1)^k b_(a,k) delta_(k/a),
nu   = sum_{n>=1} mu(n)chi(n) n^-1/2 delta_(tau_n),
tau_n = (log n)/2.
```
Then on every fixed compact smooth test,
```
nu_a = nu + (1/(12 a²)) (x nu)''' + O_test(a^-4).
```
The derivatives here are distributional, not pointwise derivatives of weights. The phase (-1)^k is essential.

## Common Laplace register

On any fixed line Re z=sigma>1, for all sufficiently large a,
```
L[nu_a](z) = D(1/2+a tanh(z/(2a))).
```
This is the exact substitution w=-exp(-z/a). On that circle the minimal real part of the D argument is 1/2+a tanh(sigma/(2a))>1 by a fixed margin. Thus the Taylor series and Euler series are legitimate, and the transformed distributions are uniformly bounded *at every imaginary frequency* on the line. For bounded z the argument of D is 1/2+z/2-z³/(24a²)+O(z⁵/a⁴). The limit is exactly L[nu](z); its derivative with respect to the D argument equals -2 L[x nu](z). Consequently the first correction is z³/(12a²) L[x nu](z), giving the stated differentiated-atom term. For the remainder, use the same expansion for |Im z|<=c a with small fixed c and bound it by O((|z|⁵+|z|⁶)/a⁴) using uniform Dirichlet-series derivative bounds; outside that range rapid decay of the Fourier transform of the fixed compact test absorbs the uniformly bounded transforms. This proves the test-function estimate without any assumptions about L-function zeros.

## A local Airy read of one integer's term

Fix n>1 and ignore its weight mu(n)chi(n)n^-1/2 for a moment. The n-term's coefficient distribution has Laplace transform exp(-a log n tanh(z/(2a))). Explicitly its atom at k/a has coefficient
```
m_(a,k;n) = (-1)^k n^-a [L_k(2a log n)-L_(k-1)(2a log n)],
```
with L_-1=0. Write tau=tau_n, beta=(tau/4)^(1/3), and y_k=a^(2/3)(k/a-tau). Uniformly when y_k stays in a fixed bounded interval,
```
a^(1/3) m_(a,k;n) -> beta^-1 Ai(-y_k/beta).
```
Equivalently the single atom's front has width a^-2/3 in the k/a clock and coefficient spacing a^-1/3 in the scaled coordinate. The local result is about one Dirichlet atom; the combined arithmetic sum is only asserted to converge weakly as above.

To see the profile, recenter and use z multiplied by a^(2/3). The transform becomes
```
exp(tau z a^(2/3) - a log n tanh(z/(2 a^(1/3))))
                         -> exp(tau z³/12).
```
On a fixed line Re z>0, integrate over one fundamental imaginary period of the y lattice, namely [-pi a^(1/3),pi a^(1/3)]. There is a uniform Gaussian bound C exp(-c (Im z)²) throughout that interval: use
```
Re tanh(x+iy) = sinh(2x)/(cosh(2x)+cos(2y))
```
and subtract its value at y=0. The difference is bounded below by a positive constant times x [1-cos(2y)] for small x, and on the given period this is enough to pay a fixed multiple of (Im z)² in the exponent. Lattice Fourier inversion and dominated convergence therefore give the pointwise limit uniformly on compact y. The inverse contour is beta^-1 Ai(-y/beta), by the [Airy integral representation](https://dlmf.nist.gov/9.5). The n=1 packet remains the exact atom at zero.

This makes the earlier cutoff comparison geometric: finite n cutoffs become finite atom-time cutoffs, and the changing Cayley scale does not remove the signed self-cancellation among integers. The Airy boundary and the cubic correction come from the same tanh term.

Archive prompts: the two-sentinel Laguerre obstruction (9d960cdd), the mediant denominator clock (7b9d6466), and complete monotonicity for Appell squarefreeness (da993766). They suggested separating the global clock from one integer's transition layer and reading the first nonlinear term before aggregating signs.
