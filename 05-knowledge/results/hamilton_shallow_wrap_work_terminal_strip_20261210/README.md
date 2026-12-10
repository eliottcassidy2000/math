# Conditional work has a triangular terminal strip and a hidden second-order mean

In the limiting [joint Haar law](https://github.com/eliottcassidy2000/math/tree/789728a9040bfadeee3c2fbbbaf8b3b8358d700a/05-knowledge/results/hamilton_shallow_wrap_joint_work_cycle_tail_20261210), write c for the normalized maximum cycle count and V for twice the least work divided by Bq. Euler found the first-order CDF correction at fixed interior v and observed that it cancels in the mean. Keeping the terminal strip gives the next correction and indeed the full conditional power-moment expansion.

Put a=1/(2c²). For fixed integer j≥0, let
\[
n_0=\frac1{j+1},\qquad
n_1=\frac12-\frac{j-1}{j+2},\qquad
n_2=\frac{(j-1)(j-2)}{2(j+3)}+\frac{4-j}{3}.
\]
Then
\[
\mathbb E[V^j\mid C=c]
=n_0+(n_1-n_0)a+(n_2-n_1-\tfrac23 n_0)a^2+O_j(a^3).
\]
For j=1 this gives
\[
\mathbb E[V\mid C=c]=\tfrac12+\frac1{24c^4}+O(c^{-6}),
\qquad
\mathbb E[V\mid C>t]=\tfrac12+\frac1{72t^4}+O(t^{-6}).
\]
So the mean approaches a half from above, despite the cancellation at order c^(-2). The first-order coefficient for arbitrary j in powers of c^(-2) is −j(j−1)/[4(j+1)(j+2)]. In particular the variance is 1/12−1/(24c²)+O(c^(-4)).

## The two integrations

In one symmetric half of the Haar chart use θ∈[0,1/2], with V=θ(1−θ)/a. Let b∈(0,1/2) solve b(1−b)=a. For large c, the θ-width is 2a/(1−θ) from 0 to a and 2a/[θ(1−θ)]−2 from a to b. Normalize their integrals by 2a² before taking ratios.

In the first piece set θ=a t. The normalized j-th raw integral is
\[
\int_0^1 t^j(1-at)^{j-1}\,dt
=\frac1{j+1}-\frac{j-1}{j+2}a+
\frac{(j-1)(j-2)}{2(j+3)}a^2+O_j(a^3).
\]
In the second piece set θ=a(1+a u). Then u ranges from zero to 1+2a+O(a²), V=1+a(u−1)−2a²u+O(a³), and the normalized width times d u is (V^(-1)−1) du. The terminal integral of (V^(-1)−1)V^j is
\[
\int_0^1\{a(1-u)+a^2[u^2+1-j(1-u)^2]\}\,du+O_j(a^3)
=\frac a2+\frac{4-j}{3}a^2+O_j(a^3).
\]
Extending the integral from 1 to the true upper limit costs O(a³), because the leading integrand vanishes at 1. Add the two pieces; for j=0 the normalization is 1+a+(5/3)a²+O(a³). This proves the power-moment formula. The tail mean follows by integrating c^(-4) against the tail density asymptotic (1/ζ(2))c^(-3)(1+O(c^(-2))). Its conditional average is t^(-4)/3+O(t^(-6)).

## How the distribution approaches uniform

The terminal strip in the V coordinate is exactly 1−a≤V≤1. At v=1−a ξ, 0≤ξ≤1, the conditional density tends to ξ uniformly: on that strip the width in the other Haar coordinate is 1/v−1, proportional to aξ, and the Jacobian and total normalization have uniform expansions there. In the complementary region the density is 1+a(3v−1)+O(a²) uniformly. Thus the first-order signed change has a regular density and a concentrated negative endpoint correction: for any continuous test f,
\[
a^{-1}\left(\mathbb E[f(V)\mid C=c]-\int_0^1 f(v)\,dv\right)
\ \longrightarrow\ \int_0^1(3v-1)f(v)\,dv - \tfrac12 f(1).
\]
In particular TV distance from uniform is asymptotic to 1/(3c²), and Wasserstein-1 distance is asymptotic to 2/(27c²). The regular positive mass is a∫_{1/3}^1(3v−1)dv=2a/3; the strip contributes no positive mass at order a. For Wasserstein-1, the bulk CDF shift is a(3v²/2−v); its absolute integral is 4a/27, and the strip width O(a) makes its contribution O(a²).

One can also locate the sign switch near the interior quantile 2/3 more precisely. In the bulk the raw CDF numerator is −2a log(1−θ), θ=(1−sqrt(1−4av))/2. Dividing by the normalization gives the second term a²(10v³/3−3v²/2−2v/3); at v=2/3 it equals −(10/81)a², whereas the derivative of the first-order polynomial is 1 there. Therefore the interior crossing is 2/3+5/(81c²)+O(c^(-4)).

The companion quadrature at c=64 gives scaled mean correction .0416794 versus limiting 1/24=.0416667, and the scaled j=2,3 corrections −.0416563 and −.0749880 versus −1/24 and −3/40.
