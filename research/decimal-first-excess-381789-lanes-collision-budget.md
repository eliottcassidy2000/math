# A collision-budget bound to 381,789 decimal carry lanes

Status: exact finite first-excess window, not an all-lane noncentral exclusion and not a result about digits of pi.

Use the notation of [Hadamard's noncentral coupling](https://github.com/eliottcassidy2000/math/commit/ca6d74b2ce4c1bbcaf3c2b4085ca8dcdfec4e77e):
at fold m=19 in radix 10, C=92378, M=C+1=92379, A=75601,
D=M-A=16778. A good row has two choices with weights C and 1,
and all other rows have total at most A. Couple all initial
carries by independent shared uniforms, one at each position.
Each realization has at most one reflected return by monotonicity.

At a step, keep the shared uniform out of the two extreme intervals
of length 1/M. If this happens at all r steps, a return path of a
noncentral target must use at least one bad row. (Otherwise all its
digits are central.) The event has probability (1-2/M)^r, *without*
a union bound over the steps. In the event use weight cap A M^(r-1),
even if there is no return. Outside it use M^r. Thus

    noncentral / M^r <= 1 - (D/M)(1-2/M)^r.

For the lower bound use [Kaczynski's exact interval polymer model](https://github.com/eliottcassidy2000/math/commit/5c3d29c288bc6f733b9584b4cc4db4102c66c44b).
Take a minimum-defect central word. Its adjacent nonzero carry states
are incompatible if only singleton excursions are allowed. Let each
position be independently occupied with probability 1/M. The total
unrestricted singleton mass is exactly (1+1/C)^r before multiplying
by the empty path C^r. A cycle edge is occupied at both ends with
probability 1/M^2; exclude these by the union bound over r named edges
(this is safe also at r=2). Odd r has no defects. Even r has one
defect, where occupancy contributes a factor 9/11. Bounding this
additional loss by (2/11)/M gives, uniformly in parity,

    central / M^r >= 1 - r/M^2 - (2/11)/M.

The two bounds strictly separate as long as
D M (1-2/M)^r > r + (2/11) M. The left side decreases and the right
side increases. The comparison at 381789 and 381790 is exact:

```js
const M=92379n,D=16778n,R=381789n;
const left=11n*D*(M-2n)**R;
const right=(11n*R+2n*M)*M**(R-1n);
if (!(left>right && left*(M-2n)<=right*M+11n*M**R))
  throw Error("uniform comparison cutoff");
```

Combining with the all-r central theorem gives the complete decimal
first-excess maximizer classification through 381789 lanes. No
enumeration of target residue words is needed. Failure of this
sufficient comparison at the next rung is not an actual competitor.

## Archive splices
- [Gilbreath fair-copy coupling](https://github.com/eliottcassidy2000/math/blob/main/research/gilbreath_fair_copy_log_free_gaussian_coupling_20261214.md): one common observation covers all starting carries.
- [Odd-clock dilute conditioned defects](https://github.com/eliottcassidy2000/math/blob/main/05-knowledge/results/kaczynski_odd_sliding_clock_dilute_conditioned_poisson_20261211.md): neighboring defects, not the full count, consume the leading cost.
- [Poset conditional insertion quantiles](https://github.com/eliottcassidy2000/math/blob/main/research/poset-conditional-insertion-exact-comparison-quantiles.md): follow the same quantile through all competing conditional charts.
