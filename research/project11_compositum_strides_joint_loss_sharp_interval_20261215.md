# Every separate Frobenius chart can recover the pivot while their common stride loses it

[Hadamard's marked-slot theorem](https://github.com/eliottcassidy2000/math/blob/c13d5579b4f5229bf841dfa63f393014c3afbb3f/research/project11_strided_descent_prescribed_jet_slots_20261215.md) prescribes a survivor for one completed stride. This is a simultaneous version with a strict asymmetry: require **every separate stride to recover the entire prime-field chart**, while the sparser stride common to them may have any survivor in an exact range. It is the fixed-Q model for [M63074](https://github.com/Deicyde/alpoge-dec14/blob/e4d4ff2f8631c051f6ddfc27bb8e47996bd4ff92/Arithmetic/project-11/src/P/M63074.lean#L99-L120), not an assertion about which packets the source returns.

Let M be the compositum of the completed strides' fixed fields E_i inside coefficient field L. Assume each E_i is proper in M. Put g=[M:F_p], m=min_i [M:E_i]. On a fixed r-dimensional admissible base chart require that each E_i stride have full coefficient rank r, but the M stride have rank r−k. Assume [L:M]≥r−k. Then the possible losses d in prime-field dimensions on the common stride are exactly
```
ceil(m k/(m−1)) ≤ d ≤ min(r, g k).
```
Every specific (r−d)-dimensional survivor in the same base chart is possible, with the same linear source input and ordinary descent space. If the interval is empty no such packet exists. In finite fields with stride lengths given, the compositum corresponds to the least common multiple of the fixed-field degrees; this is the intersection of the full step subgroups, not a combination using the union of their readings.

Proof: in prime coordinates of the named independent slots, let R≤M^r be the M-linear relation space of dimension k. By the scalar-expanded relation criterion, its F_p coordinate rows have span of dimension d. Change prime coordinates so that R⊂M^d×0. Each E_i-full-rank condition says R∩E_i^r=0. Taking dimensions over E_i inside E_i^d extended to M yields [M:E_i]k+d≤[M:E_i]d. The tightest is the smallest relative degree m. Flattening k rows gives d≤gk.

For construction choose α of full degree g in M and use independent coordinate blocks. For d≤2k split k into d−k positive parts at most m−1. A part k_j makes a block of length k_j+1 whose coefficient tuple is (1,α,...,α^k_j) times one independent M-direction. Every E_i still sees full rank because α has relative degree [M:E_i]≥m. Over M the relation space has dimension k_j, and no nonzero prime direction descends: a scalar making all coefficients prime would have to make 1 prime and α prime at once. For d≥2k take k blocks each with just one relation, of lengths between 2 and g summing to d. On a length-l block use relation (1,α,...,α^(l−1)), realized by the quotient of M^l by that vector. Its span misses all E_i^l, since a nonzero scalar making the first two coordinates lie in E_i would force α∈E_i. Flattening the one relation has rank l, so its prime-field loss is exactly l. Add r−d independent one-coordinate blocks; the quotient embeds in L as an M-vector space by capacity. Base-coordinate changes place the survivor anywhere inside the fixed chart and do not affect the E_i tests.

**Minimal contrast.** In F64 with E_i=F4,F8, the tuple (1,α) with α of degree six passes each separate completed stride and fails the common stride entirely. The dual relation counts also see two outcomes at r=3,k=1: a common survivor has either dimension one or zero. This is a read-selection failure, not a failure of combining both banks: their union already contains all ordinary descents.

**Rank-one relation census.** For two fields of degrees a,b with compositum degree g and intersection degree c, count M-projective relation lines normalized so the first nonzero coordinate is 1. At loss d the number with all separate reads healthy is
```
([g−1 choose d−1]_p − [a−1 choose d−1]_p
 − [b−1 choose d−1]_p + [c−1 choose d−1]_p)
× Σ_(s=0..r−1) p^s Π_(j=0..d−2)(p^s−p^j).
```
Here the square brackets are Gaussian binomials (zero outside their range). Choose the coefficient span of dimension d containing 1, avoiding containment in either proper field; then the s trailing coordinates must span its quotient by 1, and each quotient coordinate has p lifts. Early zero positions are determined by s. For F64/F4,F8 at r=2 there are 54 qualifying lines, all losing two directions; at r=3 there are 378 lines losing two and 3,696 losing all three. These are counts on normalized model lines, not a probability model for an actual source witness.

[Replay](../04-computation/project11_compositum_joint_loss_replay.js): scans the small binary lines and checks block-size feasibility in 373,652 parameter cases. This keeps the source Q fixed for supplied admissible slots, but neither proves that the actual capped chart has those slots nor chooses a common integral pivot across primes.
