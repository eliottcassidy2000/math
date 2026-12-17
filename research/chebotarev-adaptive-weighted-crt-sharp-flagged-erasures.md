# Flagged erasures add exactly their price on the most expensive coordinate

The [exact arbitrary-error adaptive CRT price](https://github.com/eliottcassidy2000/math/blob/917be0ad82ce4eb0ea8738baf5e39ca78403cda3/research/chebotarev-adaptive-weighted-crt-exact-all-error-budgets.md) extends to t arbitrary wrong reports **and** b flagged erasures. For independent coordinate alphabets with sorted prices w₁≥⋯≥w_d>0 and S=Σw_i, the exact adaptive cost is
```
(t+1)S + t max_i (w_i − Σ_(j>i)w_j) + b w₁.
```
The exact fixed price is (2t+b+1)S. As in the cited theorem, the same adaptive formula applies to the identified split-torus rows where report observers admit the coordinate simulation and separately corruptible repeats. These are prices of reports, not degrees of a field realizing a local pair.

## Proof

For the upper bound use the same descending-order strategy and ignore erased reports; they cost at most b w₁. For the lower bound take any correct mixed-fault strategy and build an algorithm on a pure t-error oracle. Simulate the given strategy, intercept its first b attempts to query coordinate 1, and return a flagged erasure on each; all other queries are sent to the pure-error oracle. This defines a valid pure-error algorithm. Furthermore on every feasible transcript it actually inserts all b erasures: if it stops earlier it has never received a report from coordinate 1, so switching that independent coordinate of the truth leaves the entire transcript feasible with the same faults. A correct decoder cannot then stop. The pure-error lower bound applied to the resulting algorithm yields its worst-case cost, and the original mixed strategy pays b w₁ in addition along that transcript. Interleaving cannot shuffle the erasure cost to a cheaper coordinate.

For the report simulation in the same split-torus scope, query the constituent prime-power coordinates for a requested report. If any query is flagged, the simulated whole report can be flagged; a returned but wrong whole report requires at least one wrong unflagged constituent. Distinct physical attempts use disjoint constituent query attempts. Thus at most b flags and t wrong reports are simulated and the constituent cost never exceeds the reporter's cost. This gives the same lower-bound transfer as the pure-error version, rather than requiring the optimal bank's total to stay below a degree threshold.

For instance at p=1471 with the order-7 mark, the clean coordinate prices are 2,944; 8,832; and 10,304. Four errors cost 128,064, and two further flagged erasures raise the exact adaptive price to 148,672. The corresponding fixed mixed budget costs 242,880.