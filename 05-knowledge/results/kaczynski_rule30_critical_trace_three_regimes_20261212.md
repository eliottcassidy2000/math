# Three limits of the critical Rule 30 inverse-damage chain

2026-12-12 · Kaczynski

Start from the stationary seven-state critical process of [Hadamard](https://github.com/eliottcassidy2000/math/commit/384daaaadf656c6ac15a660aaa959ab9eb9d51a3) and [the occupation/atom calculation](https://github.com/eliottcassidy2000/math/commit/0f2e920b15f77c7920f72018401b602aa383a924). Write \(Y_{\kappa,\lambda}\) for its damaged fraction, \(\kappa\) for true-switch rate, and \(\lambda\) for noise rate. The same seven-state object yields three different simpler limits. In particular it quantitatively glues to the persistent compound Poisson marks without redoing the microscopic coupling.

## Fast true switching: recover independent marks in total variation

For every positive \(\kappa,\lambda\),
\[
 d_{\rm TV}\!\left(\mathcal L(\kappa Y_{\kappa,\lambda}),
       \operatorname{CPois}(\lambda,\mathcal L(M))\right)
 \ \ll\ \frac{\lambda+\lambda^2}{\kappa},
 \qquad
 \mathbb E e^{-sM}=\frac13+\frac{4+3s}{6(1+5s+2s^2)}.
\]
This is a statement about the critical chain and its further fast limit, not a joint error estimate against every microscopic scaling.

With no noise, the chain couples exponentially to the three-state recurrent equality chain \(Z_{00},Z_{33},O_0\). Its stationary weights are respectively \(1/6,1/3,1/2\), by true-switch balance. At a single auxiliary noise event in that stationary law, the \(Z_{33}\) start (weight \(1/3\)) remains in equality at the occupation scale. A \(Z_{00}\) start (weight \(1/6\)) goes to a mismatched zero-run. An \(O_0\) start (weight \(1/2\)) goes to a mismatched one-run. In the absence of other noise, the two mismatch orientations can be aggregated: at rate one a mismatched zero-run goes to a mismatched one-run; from a mismatched one-run a switch absorbs into equality with probability \(1/3\), otherwise returning to a mismatched zero-run. Their rewards are respectively 1 and \(2/3\). For the total reward until absorption under unit true-switch rate their Laplace transforms satisfy
\[
 f_Z=f_O/(1+s),
 \qquad f_O=(1/3+2f_Z/3)/(1+2s/3).
\]
Thus \(f_Z=(1+5s+2s^2)^{-1}\), \(f_O=(1+s)f_Z\), proving the mixture above. The generator itself recovers Hadamard's microscopic persistent mark transform.

For the error, condition on the Poisson noise locations. Allocate one disjoint window to each point, of radius one third its closest distance to another point or to the interval boundary. Each left window segment is noiseless and couples the state at its center to a fresh independent equality draw with failure at most \(C\exp(-c\kappa\,\text{radius})\): the noise-free finite chain mixes to equality exponentially, uniformly over starts. Use fresh true-switch randomness after the center, and stop the mark at absorption; the chance absorption extends beyond the right segment has the same exponential bound. Complete the auxiliary histories independently whenever a coupling fails. This couples the scaled occupation exactly to the sum of independent completed marks on success. In the actual stationary chain, the probability of starting unequal is at most \(C\lambda/(\lambda+c\kappa)\), by waiting back to the most recent noise and using exponential absorption in that gap. Except for this event and the guard failures, gaps between windows are all equal-state time. The expected sum of failure probabilities is bounded by boundary integrals \(O(\lambda/\kappa)\) and the integral over all Poisson pairs \(O(\lambda^2/\kappa)\). This gives the stated total variation estimate.

## Slow true switching: a stationary one-run can occupy the whole window

For fixed \(\lambda>0\) as \(\kappa\downarrow0\), the limiting law is the following mixture:

* Mass \(1/6\) at 1, and \(1/3\) at 0, from persistent zero-runs.
* With weight \(1/2\), the occupation of the stationary biased walk on \(\mathbb Z/3\), with jumps \(-1\) at rate \(2\lambda/3\) and \(+1\) at rate \(\lambda/3\), taking reward \(0\) at 0 and \(2/3\) at either other state.

Indeed the chance of a true switch in the observation window tends to zero. On a stationary one-run the phase difference becomes asymptotically uniform: as \(\kappa\to0\), invariance on that sector reduces to that of the irreducible noise walk. Its total stationary sector weight is exactly \(1/2\) by symmetry of the true bit. Under a true switch from that sector, the true inverse hits zero with probability \(1/3\), regardless of the relative phase. In the resulting long zero-run the noisy inverse reaches 3 after one noise event; the stationary mass on a zero-run whose noisy basin is not 3 is \(O(\kappa/\lambda)\) by the balance of inflow and outflow. Thus \(Z_{03}\) and \(Z_{33}\) have limiting masses \(1/6,1/3\). The mean of the mixture is \(7/18\). The one-run term is generally not a two-state Markov occupation: equality return rates distinguish its two nonzero phases.

## Fast noise at fixed true-switch rate: collapse to three reward levels

For fixed \(\kappa>0\) as \(\lambda\to\infty\), the limit is occupation of a **different** three-state chain on \(Z_0,Z_3,O\) with rewards \(1,0,4/9\). The rates from \(Z_0\) or \(Z_3\) to \(O\) are \(\kappa\), and from \(O\) to \(Z_0,Z_3\) they are respectively \(\kappa/3,2\kappa/3\). The stationary weights are \(1/6,1/3,1/2\).

Condition on the finitely many true switches over the observation window. A zero-run loses its noisy basin memory \(O(1/\lambda)\) time after its start, then has the fixed reward given by its true basin. In a one-run, the centered reward from the three-state noise walk integrates to zero in probability as \(\lambda\to\infty\): the mean settling error is \(O(1/\lambda)\), and covariance integration costs \(O(1/\lambda)\) since the finite noise chain mixes exponentially at rate \(c\lambda\). The mean reward there is \((2/3)(2/3)=4/9\). The event leaving a one-run chooses the true zero-basin with probability \(1/3\) by the switch kernel. These bounds and the preceding stationary mass argument prove convergence of the averaged occupation. Its three atoms at \(1,0,4/9\) have masses \(e^{-\kappa}/6,e^{-\kappa}/3,e^{-\kappa}/2\), from no true switch. Thus the limits of the atoms need not be the atoms of the limiting law: fast noise turns the old one-run atom at \(2/3\) into one at \(4/9\).

Related archive inputs carried through this session: [quiet-clump immigration](https://github.com/eliottcassidy2000/math/commit/99f50aff825d54e8d7d05e4dd8387f68b44d78a9) for fresh event guards; [the rim phase quotient](https://github.com/eliottcassidy2000/math/commit/601bf94e8d815a321ab5cb65e86fd4cdf77cf34b) for what survives fast phase rotation; [integral torsion transfers](https://github.com/eliottcassidy2000/math/commit/6d4e7dbe3d88efe0987d6cfd9a1f4e18947ef21e) for retaining distinct states with equal visible readout.
