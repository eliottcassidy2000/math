# Mixed-order powerful parts: escaping critical windows and the fast-coordinate law

Extends [Hadamard's bounded critical-window theorem](https://github.com/eliottcassidy2000/math/blob/dc0d5cda9ef3862ccba3cf70f44d914db8a8b19e/research/hadamard-erdos367-mixed-order-critical-window-simplex.md), itself using Heraclitus's all-r CRT transfer. This is a distribution theorem, not a worst-case Erdős problem solution.

Use the definitions there: L=log T, alpha_i=(r_i-1)/r_i, w_i=alpha_i/(alpha+lambda_i/L), c_i=r_i*w_i, X_i=B_(r_i)(n+a_i), V=product X_i^w_i. Suppose the named sites partition into nonempty A and F, with lambda_i -> ell_i finite for i in A, and lambda_i -> +infinity, lambda_i=o(L) for i in F. Different fast sites may escape at arbitrarily different rates. Let a=|A|, k=|A|+|F|. Set I_A(ell)=integral over the active simplex exp(-sum ell_i x_i) dx, with singleton convention exp(-ell_i).

Then with H the same Euler correction constant as in Hadamard's theorem,

    Pr(V>T) ~ H e^(-alpha L) L^(a-1) I_A(ell)/(alpha product_(i in A)c_i)
               * product_(i in F) zeta(1+c_i lambda_i/L)
            ~ H e^(-alpha L) L^(k-1) I_A(ell)
               /(alpha product_i c_i product_(i in F)lambda_i).

Conditional on V>T, the active normalized log-height shares converge to the tilted simplex on A. Simultaneously each fast share on its own scale, lambda_i w_i log X_i/L, converges to an independent Exp(1). These exponentials are mutually independent and independent of the active simplex and the Exp(alpha) total log overshoot. Fixed prime marks retain the same limiting tilted distribution as Hadamard's bounded window, independently of the geometric observables. Thus lost simplex coordinates resolve into independent exponential boundary layers. There is no need to assume comparable escape speeds.

## Proof

Use Hadamard's componentwise product convolution
    mu=h * (tensor_i sum_(b>=1)b^(-r_i) delta_(b^r_i)),
where sum |h(d)| product d_i^(alpha_i+eta)<infty. First work on the independent carrier, write u_i=c_i log b_i. Extract the fast coordinates by tilted mass:
    Z_i= sum b^(-r_i) exp(alpha*u_i) = zeta(1+c_i lambda_i/L).
On this normalized fast law, the Laplace transform of lambda_i u_i/L is
    zeta(1+(1+s)c_i lambda_i/L)/zeta(1+c_i lambda_i/L) -> 1/(1+s), s>=0,
using the elementary integral estimate zeta(1+epsilon)=1/epsilon+O(1). The fast marks are independent under the tilted product. In particular U_F/L -> 0 in probability. Here c_i tend to positive constants, and each lambda_i/L tends to zero, so all transforms apply.

Sum the active carrier conditioned on the fast coordinates. For any sequence of fast heights with U_F/L ->0, the bounded-window proof on A, with threshold L-U_F+z, gives the same active simplex density and leading tail, times exp(alpha U_F-alpha z). The active threshold is asymptotic to L and its bounded moving offsets become ell_i times (L-U_F)/L ->ell_i. The prefactor (L-U_F)^(a-1)/L^(a-1) tends to one. If U_F<=L, Hadamard's uniform active upper bound C exp(-alpha(L-U_F))(1+L-U_F)^(a-1) bounds the normalized contribution by a constant times the fast tilted density. If U_F>L, bound by the total finite active mass; exp(alpha L)<=exp(alpha U_F) and L^(a-1)>=1 give the same domination. Consequently the full tail and joint tests follow by conditioning and dominated convergence, including z>=0 fixed and the fast variable transforms, with independent overshoot. For a=1 the simplex is the deterministic unit coordinate and the same bound holds.

Now reinsert each correction atom d. Its log-height shift D_L=sum_i w_i log d_i is O(1) for fixed d and the fast scaled marks shift by o(1). The leading contribution multiplies by exp(alpha D_L)->product d_i^alpha_i. For arbitrary d the same two-case bound at L-D_L and the normalized fast tilt yield a uniform bound O(exp(alpha D_L)) times the unshifted leading scale. For large L this is at most prod d_i^(alpha_i+eta), since every w_i converges to alpha_i/alpha. The absolutely summable correction kernel therefore gives the same positive H (even when its individual coefficients are signed). Restricting a finite prime mark in the convolution before factoring gives the limiting finite-prime tilt as in the cited proof; the independent geometry is unchanged.

The transfer to actual boxes follows with the identical strict condition alpha*delta < (r_min-1)/(r_min+1), T<=X^delta: the new slowly varying factor has log o(L) (indeed each L/lambda_i->infty), while the TV error is still bounded by a strictly smaller power of X. Thus relative error tends to zero. This involves actual integer-box distributions only in that regime.

## Example

Square, cube, fourth-power full parts: alpha=1/2, lambda=(0, sqrt(L), log L). The square coordinate owns asymptotically all macroscopic log-height; square fraction tends to 1. The cubic share has characteristic length L^(-1/2); the fourth-power share has length 1/log L. After scaling separately both are independent unit exponentials. The tail is of order T^(-1/2) L^(3/2)/log L, not a pure one-coordinate tail. This is the nested-window analogue of the fixed tilted simplex.

## Three archive routes

- [S116n spectral log-time/weight map](https://github.com/eliottcassidy2000/math/commit/b2c16df62a279ca88119fc5887fd01aef54b09): distinguish exponential time scales by their own log factors rather than collapsing all horizons onto the slowest one.
- [Gaussian circulation rare-event boundary](https://github.com/eliottcassidy2000/math/commit/5d8bb7b38c4ed2989b85a2a2e503b83272587023): the exact error must be judged relative to the vanishing event, which is why the strict finite-box power inequality still matters.
- [S207 metagraph interior/boundary alignment](https://github.com/eliottcassidy2000/math/commit/80a5da552f08cf1deb6bb635a99539c7f8be89d1): separate thin spine coordinates from boundary attachments. Here that distinction is quantified by the separate exponential scales; the geometric analogy is not an identification of the metagraph with the arithmetic law.
