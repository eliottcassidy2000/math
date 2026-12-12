# Live-prime downward shocks are a Poisson process in time and size

Use the [dynamic Poisson model](https://github.com/eliottcassidy2000/math/commit/a67971b254a5ac0fd8ccf862dda74b1f8bcbb41c) and its [compensated harmonic path](https://github.com/eliottcassidy2000/math/commit/62e842bcda44e708f58407b66db0996626963f95). Initial points x have intensity dx/b and independent Exp(1) deaths at time t. A death at t creates a downward jump of size z=e^t/x. The marked point process of pairs (t,z) is Poisson with intensity
\[
 \frac{dt\,dz}{b z^2}.
\]
In particular, if J_U is the largest single downward jump on [0,U], then
\[
 \Pr(J_U\le z)=\exp[-U/(b z)].
\]
Its time is uniform on [0,U], independent of its size. Jump maxima on disjoint time windows are independent. The whole jump record on [0,U] is independent of the terminal live-prime point process (and hence of its compensated harmonic reading). It is not independent of the initial live configuration.

## Jacobian proof and exact reversed drive

The initial marked intensity is dx*e^-t dt/b. At fixed t, put z=e^t/x, so |dx|=e^t dz/z^2. This proves the intensity formula. Independence from the terminal process is Poisson splitting by death before or after U, and the extrema formulas follow from the resulting Poisson void and conditional marks.

More explicitly, the reverse path on [0,U] starts at the terminal live process, lets surviving positions expand, and adds births at normalized positions y with intensity dt*dy/b, independent of the terminal process. Their reciprocal sizes are exactly the Poisson measure above. The reversed compensated scalar path obeys the Ornstein–Uhlenbeck transition with drift -Z and a spectrally positive 1-stable Levy drive. In the compensation convention of the prior note, if psi is the logarithm of the stationary characteristic function and lambda=1/b, the drive exponent is
\[
 \psi_L(\xi)=\xi\psi'(\xi)=\psi(\xi)-i\lambda\xi.
\]
Indeed the exact backward conditional characteristic exponent after time u is psi(xi)-psi(e^-u xi), independently of the starting value after subtracting its linear transport. Differentiating at zero time gives xi psi'(xi). The scale identity psi(c xi)=c psi(xi)-i lambda c xi log c gives the final equality. Thus the forward prime-edge paths have only downward jumps whereas the stationary *marginal* has its heavy tail on the positive side.

The formulas are exact in the limiting point model. A Skorokhod J1 limit for the full centered integer-prime path transfers the maximum single-jump law on a compact interval: under a uniform time-change comparison the sup of jump sizes changes by at most twice the sup norm difference, and the limiting endpoints have no jumps almost surely. No claim is made for unrestricted composite survivors.
