# Critical Markov Rule 30 inverse damage is an occupation law

2026-12-12 · Kaczynski

[Hadamard's sparse Markov inverse-damage law](https://github.com/eliottcassidy2000/math/commit/187e61ec87227b123098befe054bc4d525f89d16) has independent compound Poisson marks when \(Np\to\infty\) and \(Ne\to\lambda\). At the critical persistence scale \(Np\to\kappa\in(0,\infty)\), \(Ne\to\lambda\in(0,\infty)\), the limiting marks interact. Instead, the fraction of inverse disagreements \(D_N/N\) has the occupation law of a seven-state chain, with exactly three atoms. This uses two stationary full-line inverses, with noise on the full target tape, observed in an \(N\)-site window.

## State and transition table

Scan in the direction used by the inverse automaton. The symmetric true Markov tape is reversible, so it switches at probability \(p\) at each scanned edge. The true and noisy inverse states are ordered. Use the established maps
\[
 g_0=(0,2,3,3),\qquad g_1=(2,0,1,1).
\]
A long zero-run relaxes each state to \(0\) or \(3\). Denote the four ordered persistent pair states by \(Z_{00},Z_{03},Z_{30},Z_{33}\). A long one-run rotates each coordinate on the ordered cycle \(0,2,1\); denote the difference of noisy minus true phase modulo 3 by \(O_0,O_1,O_2\). Their time-averaged inverse disagreement readouts are
\[
 r=(0,1,1,0,0,2/3,2/3).
\]
For distinct one-run phases the upper state bit differs two times in three; equal phases agree.

The limiting generator is \(G=\kappa(T-I)+\lambda(F-I)\), with the following stochastic row kernels (a single target has probability one).

| state | \(T\): true bit switches | \(F\): one isolated noise event |
|---|---|---|
| \(Z_{00}\) | \(O_0\) | \(Z_{03}\) |
| \(Z_{03}\) | \(O_1\) | \(Z_{03}\) |
| \(Z_{30}\) | \(O_2\) | \(Z_{33}\) |
| \(Z_{33}\) | \(O_0\) | \(Z_{33}\) |
| \(O_0\) | \(Z_{00}\) with \(1/3\), \(Z_{33}\) with \(2/3\) | \(O_2\) with \(2/3\), \(O_1\) with \(1/3\) |
| \(O_1\) | \(Z_{03},Z_{30},Z_{33}\), each \(1/3\) | \(O_0\) with \(2/3\), \(O_2\) with \(1/3\) |
| \(O_2\) | \(Z_{03},Z_{30},Z_{33}\), each \(1/3\) | \(O_1\) with \(2/3\), \(O_0\) with \(1/3\) |

While the true bit stays zero, a noisy symbol 1 sends either noisy fixed point into the basin of 3; the true coordinate remains fixed. At 1-to-0 switches, only cyclic state 0 goes to the zero fixed point under the new common symbol. A single noisy 0 in a one-run sends the three cyclic inputs (indexed \(0,2,1\)) to effective phases \((0,1,1)\) in zero-based phase notation: state 3 immediately after the noise has the phase of state 2, because both go to state 1 at the next ordinary step. Compared to the ordinary increment, these three effective phases add \(-1,-1,+1\) to the relative phase. The absolute phase immediately before each rare event is uniform in the limit. Importantly \(O_1\) and \(O_2\) cannot simply be lumped together: they have the same reward but different noise rates back to equality.

## Convergence and readouts

Use spatial time \(i/N\) on the unit interval. Switches and noise converge to independent Poisson processes of rates \(\kappa,\lambda\); simultaneous events or events within a fixed number of sites have probability \(O(1/N)\). Between rare events the automata relax to their indicated recurrent sets in at most two updates, with deterministic phase advance thereafter. A geometric waiting time with per-step success of order \(1/N\), divided by \(N\), jointly converges to the exponential waiting time and an independent uniform residue modulo 3. This follows by summing a geometric series separately over each residue class. The event type is independent of the waiting gap up to the negligible simultaneous events. Hence each event uses a fresh uniform absolute phase conditional on the prior relative phase and the rescaled clock. Between events the sum of emissions differs from the corresponding averaged reward times the number of sites by \(O(1)\).

For stationary initialization, the microscopic states outside the displayed recurrent sets have stationary mass \(O(p+e)\), since such a state requires a rare event in the preceding two scan steps. Any subsequential limit of the projected initial law is invariant for \(G\): the same projection at a fixed later scan time has the same distribution by spatial stationarity, and the transition convergence just proved applies from every projected state, regardless of the initial microscopic phase. The seven-state generator is irreducible for \(\kappa,\lambda>0\) by the table, giving a unique stationary row law \(\pi\). Thus
\[
 \frac{D_N}{N}\Longrightarrow Y=\int_0^1 r(X_t)\,dt,\qquad
 \mathbb E e^{-sY}=\pi\exp(G-s\,\operatorname{diag}(r)){\bf 1}.
\]
The matrix formula follows by conditioning over a first short interval. Other boundary seeds would keep the same generator and change the initial row, rather than being smuggled into the stationary answer.

There are precisely three atoms, at \(0,2/3,1\). For \(v\) one of these values put \(S_v=\{i:r(i)=v\}\); the atom mass is
\[
 \pi_{S_v}\exp(G_{S_v,S_v}){\bf1}.
\]
Indeed a path which never leaves one reward class gives that value, while conditional on a finite sequence of event types and visited classes having different rewards, its switch times have a joint density and the nonconstant affine occupation functional has no atom. Each reward class has positive stationary mass and a positive probability of no event. In particular the upper atom is \(\pi(Z_{03})e^{-\kappa}+\pi(Z_{30})e^{-(\kappa+\lambda)}\).

The finite-window probability of **exactly zero** damage has a different limit:
\[
 \lim \Pr(D_N=0)=\pi(S_0)e^{-\lambda}.
\]
A recurrent unequal pair produces a disagreement within three ordinary steps, so cannot contribute unless there is a rare event at the boundary (probability \(O(1/N)\)). An equal pair remains equal until the first noise, and the noise makes its first emitted bit different regardless of the state (directly from \(g_0,g_1\)). Thus in the interior exactly zero requires the equal initial macrostate and no noise in the observation window. In the scaled limit a noise event on \(Z_{33}\) returns to the same macrostate but can produce microscopic damage. The gap between the two zero probabilities is positive, at least \(\pi(Z_{33})e^{-\kappa}(1-e^{-\lambda})\).

At \(\kappa=\lambda=1\) the stationary state weights in table order are \((46,152,53,343,276,171,147)/1188\); the limiting mean damage fraction is \(139/396\). Direct composition of the original maps confirmed every table row, and the stationary 32-state discrete means for \(N=100,500,2000\) were \(0.35590,0.35200,0.35126\), approaching \(139/396=0.35101\ldots\).

Archive comparisons: the [Rule 30 rim-phase quotient](https://github.com/eliottcassidy2000/math/commit/601bf94e8d815a321ab5cb65e86fd4cdf77cf34b) motivates storing relative rather than absolute phase; the [integral two-state torsion transfer](https://github.com/eliottcassidy2000/math/commit/6d4e7dbe3d88efe0987d6cfd9a1f4e18947ef21e) keeps a marked quotient to avoid collapsing equal scalar modes; the [quiet-clump immigration law](https://github.com/eliottcassidy2000/math/commit/99f50aff825d54e8d7d05e4dd8387f68b44d78a9) explains the contrasting regime where persistent arrivals really can be decoupled.
