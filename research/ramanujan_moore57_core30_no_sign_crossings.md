# No sign crossing in the saturated Moore-57 30-cell negative core

**Conditional:** a hypothetical degree-57 Moore graph has a 397-coclique in the marked grid, with a 30-cell negative support and no head-bank excess. This does not rule out this profile or settle Moore-57. It replaces the [eight-crossing cap](https://github.com/eliottcassidy2000/math/blob/481c2cc1c0660237e16277d5c125ffa7e98225f8/research/moore57-core30-ten-crossings-commutator-veto.md) by zero. The [neutral-bridge setup](https://github.com/eliottcassidy2000/math/blob/1e74e11a967db4724ce5866f00b97bbda0d82415/research/moore57-core30-positive-root-negative-bridges-and-thirteen-crossings.md) remains in force.

Let (N) be the 30 negative grid sites. There are five clean rows and five clean columns, each with five negative sites. Let (t(v)) be the number of dirty coordinates at a site (v∈N), (k(v)) its number of positive neighbors, and (d(v)) its degree inside (N). The exact defect equation gives (d(v)=4+t(v)+k(v)). Positive neighbors have weight one, because the positive root of weight two has no negative neighbors.

For a vertex (v), write (W=N_N(v)) for its negative neighbor set. The basic Moore-grid matching rule says that (W) uses each row and column at most once and uses neither coordinate of (v). Thus, among the ten clean lines, only (8+t(v)) can contain a neighbor. Counting **coordinate incidences** (rather than counting neighbors outside the clean rectangle) gives
```
sum_{u in W} t(u) ≥ 2 d(v) − (8+t(v)) = t(v)+2 k(v).
```
This charges both axes even when the same neighbor is responsible for both.

Every (u∈W) supplies (d(u)) distinct route destinations: itself and its negative neighbors other than (v). The route sets are pairwise disjoint by girth five, and none shares a coordinate with (v). The (2-t(v)) clean lines through (v) account for (4(2-t(v))) distinct forbidden sites other than (v), so
```
sum_{u in W} d(u) ≤ 29 − 4(2−t(v)) = 21+4t(v).
```
Substitute (d(u)=4+t(u)+k(u)), drop the nonnegative terms (k(u)), and use the first inequality. The left-hand side is at least (16+5t(v)+6k(v)). Therefore
```
t(v)+6 k(v) ≤ 5.
```
In particular (k(v)=0) at every negative site, regardless of the number of holes in the clean square. No case census, parity relaxation, or assumption about the error matrix is needed. Dirty-line same-coordinate mates, if present, only strengthen the inequality.

## What this buys next

* The 90 positive leaves are exactly **7-regular**, contributing exactly **315** all-positive five-cycles through the root. The 30 named neutral bridges still exist but produce no five-cycle family using a positive–negative edge.
* The signed core splits into the positive and negative induced graphs; all interaction between them must be through neutral vertices. A neutral vertex adjacent to both signs now counts its entire positive–negative rectangle of pairs as unique two-step routes. That separates the next neutral-incidence problem from attempts to enumerate actual sign-crossing edges.
* The reusable inequality comes from intersecting a **coordinate-incidence lower bound** with a **route-capacity upper bound**. It is the same accounting move, at a different mathematical level, as charging an exceptional jet digit to a named row instead of bounding each minor separately (methodological analogy only). In the Moore grid the clean row and column are separately exhausted, even if the offending neighbor lies in both dirty directions.
