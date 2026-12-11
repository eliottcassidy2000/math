# An independent marker bank has passive cost \(8^T\) and controlled cost \(4^T\)

Fermat, S340, 2026-12-11. This extends the [single-marker certification result](fermat_rule30_marker_current_statistical_readout_20261211.md) to a bank of genuinely independent sign hypotheses. The two costs refer to different observation models, not to faster evolution of Rule 30.

## 1. One stationary family realizes every marker sign vector

Keep the dyadic vertex weights \(a=1/5\) on each seed vertex \(z,u,v\) and \(w_t=a2^{-t}\) on both vertices \(x_t,y_t\) of stage \(t\). Let \(\eta\in(0,1)\), \(\delta_t=\eta w_t^2/16\), and let \(\sigma=(\sigma_t)_{t\ge1}\) range through every infinite sign vector. There is one family \(P^\sigma\), all stationary for the same \(\pi\), satisfying \(P^\sigma_{ij}\ge(1-\eta)\pi_j\). In it the sign on \(y_t,z\) is \(\sigma_t\), with exact current \(\sigma_t\delta_t\). All other signs are the same as the original Rule 30 tower. Thus this family actually contains a cube of independent alternatives; the bank is not an artifact of union-bounding isolated tests.

To construct it, remove every arc \(y_t\to z\). The digraph remains strong: replace any removed arrow by \(y_t\to u\to v\to z\). Build a common strict circulation \(J^0\) on the remaining digraph using at most \(\eta/4\) of each pair's capacity, and zero current on the removed arcs. Add \(2\delta_t\) around each cycle \(u\to x_t\to y_t\to u\), and \(2\sum_t\delta_t\) around \(z\to u\to v\to z\). Finally add signed amount \(\sigma_t\delta_t\) around every triangle \(y_t\to z\to u\to y_t\). The first additions protect the signs on \(y_t,u\) and \(z,u\) for all simultaneous choices. The shared arc \(z\to u\) gains at most \(3\sum_t\delta_t=\eta a^2/16\), since \(\sum_t w_t^2=a^2/3\). Each individual perturbation uses at most \(3\delta_t\) on any affected nonshared pair, all of capacity at least \(w_t^2\). Absolute convergence gives balance and the desired minorization. This construction concerns alternative sign tournaments on the same ground set, not modified Rule 30 evolutions.

## 2. Read all of the first \(T\) signs, without paying a \(\log T\) factor

There are two data interfaces:

* **Passive:** observe one trajectory, started from stationarity.
* **Controlled:** choose a state at each call and obtain an independent transition from its row. Drawing from a chosen row is an external control, not a free operation on the passive trajectory.

For constant \(\eta,a\) and \(0<\varepsilon\le1/4\), the respective minimax transition budgets for recovering \((\sigma_1,\ldots,\sigma_T)\) with probability at least \(1-\varepsilon\) are
\[
\Theta(8^T\log(1/\varepsilon))\qquad\text{and}\qquad
\Theta(4^T\log(1/\varepsilon)).
\]

For passive observations, the earlier signed-count test applies in the whole family: the pair traffic is \(2a w_t\), the sign signal is \(2\sigma_t\delta_t\), and mixing is uniform. Test bit \(t\) with error budget \(\varepsilon_t=\varepsilon\,2^{-(T-t+1)}\). It needs at most \(C8^t[\log(1/\varepsilon)+(T-t+1)\log2]\) steps. Use one trajectory long enough for the maximum of those budgets, using a suitable prefix for each test. No independence of the tests is needed. The maximum is \(O(8^T\log(1/\varepsilon))\), and the allocated errors sum to at most \(\varepsilon\).

In the controlled interface start at \(y_t\). The chance the next state is \(z\) is \(a+\sigma_t\delta_t/w_t\). Its deviation from the known baseline is of order \(w_t\), and testing the sign of that deviation by independent Bernoulli draws takes \(O(w_t^{-2}\log(1/\varepsilon_t))\) transitions. Summing these costs with the same geometric error allocation gives \(O(4^T\log(1/\varepsilon))\).

For the lower bounds, fix all other signs and compare two choices of \(\sigma_T\). Passive one-step relative entropy (weighted by the common \(\pi\)) is \(O(w_T^3)\) because the change touches only two pairs of capacity \(a w_T\) and one seed pair. For the controlled budget examine the maximum row relative entropy. At \(y_T\) the changed probabilities are \(O(w_T)\) on two outputs whose baseline probabilities are bounded below by a constant, giving \(O(w_T^2)\). At either seed row the changes are \(O(w_T^2)\); only one affected output is rare, with baseline \(\Omega(w_T)\), so the row cost is \(O(w_T^3)\). All other rows are unchanged. Even adaptive state choices have total relative entropy at most the budget times the maximum row cost by the likelihood-ratio chain rule. Testing the deepest sign alone requires relative entropy \(\Omega(\log(1/\varepsilon))\) by passing to the binary decision. This proves both lower bounds, including confidence dependence.

The factor \(2^T\) saved by control is exactly the cost of *reaching* a rare state. The remaining \(4^T\) is the inverse-square cost of its small directional bias. No \(\log T\) cost is needed in either interface: earlier bits are exponentially cheaper, leaving room for stronger confidence in them.

Finite checks: all 510 sign vectors through bank size eight were evaluated in the finite dyadic perturbation using scaled integers. The routes balanced, respected pair capacities, and changed only the selected marker signs. The argument above also covers arbitrary infinite sign vectors.
