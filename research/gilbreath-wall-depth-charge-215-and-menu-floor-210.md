# Charge 215 is sharp on the fixed 27 Gilbreath sites, and certifies the whole finite wall

The [depth-budget comparison](https://github.com/eliottcassidy2000/math/blob/4e1355666f7ee39aff92877e8f694d17cae74f42/research/euler-gilbreath-wall-depth-budget-207-218.md) gives necessary separate depths totaling 207 and a locally minimal cost-218 schedule through row 81. A coordinated reallocation lowers the **full-panel** charge to **215**: keep the [27-site schedule](https://github.com/eliottcassidy2000/math/blob/8e1caf0cc429f069b911c2134643feba2cad4575/research/gilbreath-wall-only-27-exceptions-sharp.md) unchanged except reduce depth from 8 to **3 at (21,7)**. In particular the depths at (22,6) and (24,4) are restored to 9 and 11, not the 8 and 10 of the separate 218 witness. The [streaming replay](https://github.com/eliottcassidy2000/math/blob/c8a6337e519ad912f508f82eb245f8c79494dc7d/04-computation/gilbreath-wall-only-27-full-panel-replay.js) verifies all 8,191 later wall cells; run it with `--215`. No full-row reset is claimed for this schedule.

This cost is sharp when using just the 27 indispensable sites with each depth bounded above by its published depth. If other optional sites from the 53-site menu are also allowed, the proven interval is now **210–215**. Neither bound applies to arbitrary different placements or observers.

## Exact lower tests

Credit monotonicity in the named schedule. The earlier separate floor fixes each mandatory depth except the three sites listed here:

| Site | Necessary minimum | Published ceiling | Depth in the new witness |
|---|---:|---:|---:|
| (21,7) | 3 | 8 | 3 |
| (22,6) | 6 | 9 | 9 |
| (24,4) | 6 | 11 | 11 |

On the 27-site bank there are only these three available coordinates above the floor. Enumerate every legal allocation of zero through seven additional units, rejecting a schedule when its first wall ambiguity appears. The one allocation of six additional units and the three of seven units that reach row 29 all fail before certifying through row 81. The eight-unit allocation (0,3,5) certifies through the entire panel. This gives the restricted optimum 207+8.

With all 53 sites allowed, one can place those extra units at optional sites as well. Exhaust all configurations adding zero, one or two units to the separate floor. There are 1, 29 and 433 respectively (a second unit may go to the same site if its ceiling allows it). **None reaches row 29 without a wall ambiguity.** This proves the full-menu lower bound 207+3=210. A separate [budget replay](https://github.com/eliottcassidy2000/math/blob/0c84a6e95cfef45a2b8721aed812746d4811ee21/04-computation/gilbreath-wall-separate-depth-budget-replay.js) checks the restricted optimum; its `--global-floor` option replays all 463 full-menu low-budget cases. Prefix caching is exact: a row support depends only on the schedule up to that row, so cache keys include the checked triangle size, row number and all nondefault scheduled depths so far.

The cost interaction is visible without invoking asymptotics: increasing two depths in a locally minimal schedule allows a larger reduction at a third. Therefore single-coordinate local optimality does not give the globally best bank even on the same 27 addresses.

Archive lenses: [integer gap-anchor frontier](https://github.com/eliottcassidy2000/math/blob/7972f36f41625dc1d0eb48cd29c559badcb37381/research/gilbreath-uncontracted-integer-anchor-gap-frontier.md) distinguishes mixed cost from address count; [private-owner wheel transport](https://github.com/eliottcassidy2000/math/blob/ed019a27bf7a6ab722d3e876eab4c928a7f2eb7e/research/gilbreath-full-wheels-general-width-near-half-arity.md) retains named tests under replacement; [the 27-site dropout certificate](https://github.com/eliottcassidy2000/math/blob/8e1caf0cc429f069b911c2134643feba2cad4575/research/gilbreath-wall-only-27-exceptions-sharp.md) shows why adding nearby off-wall tests cannot be ignored merely because the final output is one wall. The cap and fifteen measured difference rows are still supplied. The infinite conjecture is not inferred.
