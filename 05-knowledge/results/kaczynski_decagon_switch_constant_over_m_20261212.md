# The critical edge-dropping switch through its constant-over-m term

Extend [Euler's moving threshold](https://app.slack.com/archives/C0CR5PHT4LR/p1797076510920719), [Gauss's log-over-m correction](https://github.com/eliottcassidy2000/math/commit/b79c1e06b578b91af6c7a585d6e0ba0e349a5d12), and [the critical global optimizer](kaczynski_decagon_critical_bias_full_log_shift_20261212.md). The first lattice correction of the tilted overlap fixes the **constant / m** term of the exponentially small switching bias. This is for fixed b in (0,1).

## Formula

Use the earlier notation r=sqrt(b), beta=(1+b)/2, x_c=2r/(1+3r), L=lambda_1(x_c)=eta(x_c), and put

    theta=lambda_1'/L, phi=eta'/L, d=theta−phi, a=1/(2d), nu=theta/(2d),
    v=(1−x_c)r/L,
    K=(1+r)/[(1−r)sqrt(2 pi v)],
    K'=K·(1/(1−x_c)+phi)/2,
    chi=(1−3v)/(8v)−r/[v(1−r)^2].

All derivatives in x refer to the fixed-critical model. Perturb the first bias by beta_1−beta = u m^(−nu−1)(L/beta)^m. Define

    z_*=log(K phi/theta)/d,
    X=exp(theta z_*), Y=exp(phi z_*), g_*=(X−K Y)/2,
    u_* = −beta g_*/x_c,
    B=−theta^2 X+K phi^2 Y,
    G_2=a^2 B/4,
    G_1=−a z_* B/2 + a K'Y/2 − u_*a/beta,
    G_0=z_*^2 B/4 − Y(K' z_*+K chi)/2 + u_* z_*/beta.

Then the threshold in the scaled variable u has the expansion

    u_switch(m) = u_* − (beta/x_c)·[G_2 log^2 m + G_1 log m + G_0]/m + o(1/m).

In particular, if the right side without its little-oh term is increased or decreased by any fixed positive multiple of 1/m, the edge is respectively dropped or retained for all sufficiently large m. The sign convention agrees with Euler: B<0, so the first shift postpones dropping.

For b=1/4, in Gauss's scaling kappa=u/beta, the numerical expansion is

    kappa_switch = 1.29921481
           + 0.03897644 log^2(m)/m
           + 0.98361233 log(m)/m
           − 3.63592450/m + o(1/m).

## Proof of the new precision

The two dominant coefficient means at the varied bias are (beta+x(beta_1−beta))^m. After subtracting beta^m and dividing by L^m m^(−nu), the varying bias adds u x/beta, with exponential error. Changing the overlap parameter inside the rare terms is also exponentially negligible. The A_1 cross-overlap errors are exponentially smaller by the strict tilted gap in the fixed-critical proof, uniformly near the crossing.

For the lazy symmetric walk, the exact overlap integral is the product of the Poisson kernel and the m-th power of the characteristic function:

    (1−r^2)/(1−2r cos(t)+r^2) · (1−v+v cos(t))^m.

At zero the Poisson kernel relative to its value is 1−r t^2/(1−r)^2+O(t^4). The logarithm of the characteristic function is −v t^2/2 + v(1−3v)t^4/24+O(t^6). Integrating against the Gaussian yields the relative 1/m coefficient chi displayed above: the first correction uses the Gaussian second moment 1/v, and the second uses the fourth moment 3/v^2. Standard Taylor bounds here are uniform in a fixed neighborhood of the crossing (v stays strictly between zero and one); the complement of a small Fourier arc is exponentially negligible. Thus the overlap prefactor is K(x)/sqrt(m) times [1+chi(x)/m+O(m^−2)], with the parameters evaluated at x.

Now write x=x_c+(z−a log m)/m. The scaled correction is the leading profile

    (exp(theta z)−K exp(phi z))/2 + u x_c/beta

plus a polynomial in log m divided by m. The quadratic term in m log(lambda_1/L) is −theta^2(z−a log m)^2/(2m); the eta term has the identical form using phi. The factor K(x) contributes K'(z−a log m)/m and the lattice correction contributes K chi/m. Finally, the charge u x/beta contributes u(z−a log m)/(m beta). At z=z_*, these are precisely G_2, G_1, G_0. Products with u−u_* of order log^2(m)/m only contribute o(1/m) to these coefficients.

This expansion is uniform on compact z sets, with remainder o(1/m). The high-share minimizer has bounded z by the same comparison of exponentials as at fixed critical bias. The leading profile has a strict quadratic minimum at z_*. Replacing its minimizer by z_* changes the minimum by o(1/m): the coefficient functions are locally Lipschitz, their total perturbation has Lipschitz size O(log^2(m)/m), and completing the square bounds their possible improvement by O(log^4(m)/m^2). The uniform remainder stays o(1/m). The low-share branch has normalized value exponentially close to zero, uniformly in the switching neighborhood: the bias charge is nonnegative there, the rare correction is exponentially smaller below any fixed point left of x_c, and x=0 supplies the matching upper bound. Above x_c the first mode rules out any fixed separated share. The two branch minima are therefore separated by the sign of [x_c(u−u_*)/beta+(G_2 log^2 m+G_1 log m+G_0)/m] to o(1/m). Together with the monotonic edge-dropping onset, this proves the claimed expansion.

This concerns the numerical seam sampling model, not actual prime comparison outcomes.
