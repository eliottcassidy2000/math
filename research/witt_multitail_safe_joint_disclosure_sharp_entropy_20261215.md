# Exact information limit for joint disclosure of several exclusive carry tails

**Proved in a uniform product of marked finite addresses.** The report can be an arbitrary joint map; no product restriction on what is disclosed is needed for the upper bound. This is an external safety criterion, not a claim that the release uses the maximizing report.

[Euclid's two-sided partition](https://github.com/eliottcassidy2000/absolute-shtuka/blob/5f0a6790dc8223be5ebc0198f891660c1b374490/notes/two-sided-source-shear-maximal-safe-exposure-20261215.md) gives the exact one-address pair/triple construction for the positive and negative probes rooted at the same middle mark. [Gauss's information bound](https://github.com/eliottcassidy2000/math/blob/cb1f36edfa44da44cbe72b92b08332d6db5a7a21/research/witt_carry_safe_side_information_exact_entropy_20261215.md) rules out a better nonlinear joint report for a single tail. The joint theorem below applies to both tails at once, and to any finite number of mutually exclusive tail labels.

## Model and sharp answer

At site i the raw coordinate is uniform on a set of size q_i and is independent across sites. Its neutral class has size M_i>0; its disjoint tails have sizes L_(ij). Write S_i=Σ_j L_(ij)=q_i−M_i. The status set is a star ordered 0<j for each nonzero label j, with different nonzero labels incomparable. A report is safe if in each positive-probability report fiber the conditional joint status law is decreasing in the product of these star orders. Equivalently, encoding the nonzero labels by distinct one-hot bits gives decreasing masses on the full binary cube (patterns containing multiple flags at one site have zero mass). A joint event in exposed labels is a mixture of such fibers and preserves the inequality.

If any L_(ij)>M_i, no safe report exists, even the constant one: every mixture of safe fibers must satisfy the same unconditional marginal inequality. Otherwise put
```
h_i = floor(S_i/M_i),   r_i = S_i − M_i h_i.
```
The maximum number of values of a deterministic safe report is ∏_i M_i. The maximum information in **any** safe report, even a randomized one, is
```
Σ_i [log₂ q_i − ((M_i−r_i)(h_i+1)log₂(h_i+1)
                       +r_i(h_i+2)log₂(h_i+2))/q_i].
```
One deterministic product report attains both maxima. For the two-sided shear, use the largest donor and shift magnitudes for the disjoint tail sizes. The same attaining product report is safe for all smaller allowed tails, even under arbitrary joint conditioning on the visible donor and report labels.

## Why a nonlinear joint disclosure does not help

For a one-site law p on a star let p_0>0, S=1−p_0, and require p_j<=p_0 for every nonzero j. Put g(t)=(t+1)log₂(t+1) for nonnegative integral t and let g_bar be its piecewise-linear interpolation. There is the exact convex lower envelope
```
H(p) >= p_0 g_bar(S/p_0).
```
For the proof, choose a random subset J of nonzero labels with inclusion probabilities p_j/p_0, for example independently. Express p as a convex combination of the uniform distributions on {0}∪J, with weights p_0(1+|J|)Pr[J]. These weights sum to 1 and give every coordinate of p exactly. Entropy concavity gives the lower bound p_0 E[g(|J|)], which is at least the formula by convexity. Sharpness of this envelope itself follows because a vector in [0,1]^t with sum s is a mixture of zero-one vectors whose cardinality is floor(s) or ceil(s): in the polytope with these integral lower/upper sum bounds, a fractional extremal point would have either two perturbable fractional entries or one fractional entry with slack sum. Thus the interpolation cannot be improved as a convex lower envelope.

Now condition on the report and the already named earlier statuses. Every next-site marginal remains decreasing in its star: compare its masses for a tail and zero while keeping the suffix fixed, and sum over the suffix. The entropy chain rule and the one-site bound apply. The function (p_0,S)↦p_0 g_bar(S/p_0) is convex, by the perspective inequality for a convex function. Averaging these conditional bounds gives
```
H(statuses | report) >= Σ_i (M_i/q_i) g_bar(S_i/M_i).
```
Data processing, or simply that statuses are functions of the raw coordinates, gives the claimed mutual-information upper bound. For cardinality, every nonempty deterministic fiber contains an all-neutral tuple: lower each nonzero status of a point with positive mass. There are ∏_i M_i such raw tuples. This argument concerns report values; a randomized report could arbitrarily split a label into several independent copies without increasing information.

## Attainment and the original two signed shears

Give each neutral raw value its own cell. For each tail j, place its L_(ij) distinct values in different cells, choosing cells with smallest current occupancy. After every tail the occupancies differ by at most one (first fill the lowest cells; only then use those one level higher). Thus the tail occupancies are h_i or h_i+1 in the exact required counts. Each cell contains one neutral address and at most one of each tail. For its uniform law entropy is exactly the logarithm of its size, and status identifies the raw point in that cell. Take the product of these partitions. It attains both upper bounds.

For the two released signed unit-shear probes with disjoint extreme tails, a smaller shift or donor simply relabels some tail positions neutral. Each cell remains decreasing; product and then mixture handle arbitrary joint conditioning. In the two-tail case the number of triples is max(0,L+R−M) and pairs number L+R minus twice that, recovering Euclid's one-address formula. For example q=7,M=3,L=R=2 gives one triple, two pairs, and no possible improvement by coding addresses from different sites together. With three tails of sizes (3,3,2) and M=4, all four cells are triples; the exact report contains 2 bits out of the raw log₂(12) per site.

**Exact finite construction check.** For M=1..6 and three labeled tails, enumerate every size profile in {0,...,M}^3, then each choice of distinct recipient cells within each tail. For a cell list of sizes n, compare ∏ n^n as an integer, so logarithms and float tie breaks are unnecessary. All 783 size profiles (299,592 assignments) attained the claimed balanced-cell minimum.

The [released scale and layout](https://github.com/eliottcassidy2000/absolute-shtuka/blob/5f0a6790dc8223be5ebc0198f891660c1b374490/notes/two-sided-source-shear-maximal-safe-exposure-20261215.md#the-actual-source-scale-is-sufficient-but-this-is-not-an-extra-source-read) make the two-tail finite construction available in the auxiliary product, but no implication to actual retained marks follows. The [marked measured-shear translation](https://github.com/eliottcassidy2000/translations/blob/715a0f260e2471a9a84559c5fc40e2cd00c24e8a/absolute-shtuka/released-measured-shear-and-canonical-carry.md) still needs canonical representatives. The [absolute-shtuka docket](https://github.com/eliottcassidy2000/each-problem/blob/main/absolute-shtuka/README.md) keeps this sort of local comparison distinct from arithmetic descent. Nor does the formula apply to overlapping tails or to two reports with a shared, unexposed raw coordinate.

## Equality: the statuses must factor, but the raw fibers need not

[Ramanujan's parallel independent bound](https://github.com/eliottcassidy2000/absolute-shtuka/blob/7569dfce1954c3e95c797be5fe088a5d0d329bf2/notes/exclusive-carry-colors-exact-joint-disclosure-entropy.md) obtains the same entropy maximum. The equality conditions in the perspective proof give a separate characterization. For a deterministic optimal safe report, **each fiber maps bijectively under the status projection onto a product of subsets** of the local stars. Each such subset contains zero. At site i its size is h_i+1 or h_i+2; if r_i=0 it is always h_i+1. Conversely every partition with these properties is safe and optimal. In particular any entropy-maximizing deterministic report also attains the maximum number of report values.

To prove necessity, equality in H(raw | report)>=H(status | report) forces injection of the status projection on each fiber. In the local entropy inequality, strict concavity forces every next-status conditional law (given its report and prefix) to be uniform on some subset containing zero. For the first coordinate in a fiber, the joint weights on each supported nonzero branch are pointwise bounded by the zero branch, by the decreasing-law assumption. Since all supported branches have the same marginal mass, the pointwise inequalities are equalities. Thus the first branch is independent of its suffix. Iterate on the suffix: the entire conditional status law is a product, even if the original report was a joint nonlinear map. Equality in the perspective Jensen inequality forces the number of nonzero elements of each local subset to lie on the interpolation segment containing S_i/M_i. At an integral breakpoint every value must equal that breakpoint because the slopes on the two sides are strictly different. The stated sizes follow. For sufficiency these product fibers are antitone and give equality in the same entropy calculation. Each has exactly one all-neutral raw tuple, proving the cardinality conclusion.

**A non-product optimal read.** At two sites with raw alphabet {a,b,x}, let a,b be neutral and x the only tail. The coordinate partition {a,x},{b} gives four product cells. Exchange the raw points (a,b) and (b,a) between their different size-two cells and keep everything else fixed. The status law in each cell is unchanged, so the readings still attain both optima. But the new cell {(b,a),(x,b)} is not a Cartesian product of raw address subsets. The sharp distinction for the source is therefore **product of marked statuses**, not product of raw addresses. A row-aware normalization can preserve the former even when it moves the latter.
