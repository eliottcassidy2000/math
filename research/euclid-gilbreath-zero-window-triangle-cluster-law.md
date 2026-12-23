# Zero-window clusters in a Rule 90 triangle are literally disjoint triangles
2026-12-23 Euclid. Extends <https://github.com/eliottcassidy2000/abstract-structures/blob/ac970ef4f6792b40e4465a4e0e08619d913f9a51/frontier/gilbreath-fair-parity-zero-window-variance.md> (peer's variance factor13), Fermat's aligned macro-Poisson and his one-run repulsion/parent lift (Slack 1798034395.144639), and Bernoulli's fair conditional bias model. Actual [crypto-note 000162 README](https://github.com/anthropics/crypto-notes/blob/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000162-ram-time-in-less-space/README.md) read this session, not full formal proof: its replay of shared intermediate states motivates identifying a canonical ancestor instead of counting overlapping descendants separately.

## 1. Deterministic all-zero window decomposition
Take ANY binary input word of length N and repeatedly apply adjacent XOR. Fix L≥1. Mark every all-zero window of length L by (i,r), its starting position and depth. Adjacency of marked points is the six nearest-neighbor offsets in the triangular index plane (±1,0),(0,±1),(1,−1),(−1,1).

**Every connected component is a filled triangular Young diagram. These triangles partition the zero-window set, with an exact unique ancestor rule.**
- Each maximal zero run of length ℓ≥L in the input generates one triangle of side ℓ−L (side measured in unit lattice steps, so size binom(ℓ−L+2,2)).
- Each maximal ONE run of length ℓ≥L+1 in ANY row generates one triangle of side ℓ−L−1 starting in the next row (size binom(ℓ−L+1,2)).
- No other clusters exist. In particular these actual window clusters are disjoint even though their underlying dependency cones can overlap.

Proof. A zero window at positive depth r has a uniquely determined parent interval of length L+1 beginning at the same i. All parent bits must agree. If they are zero, repeat the lift; if they are one, stop. The unique termination is either a maximal containing ONE run at some depth or a zero run at input depth. Conversely a constant run makes a full zero run one cell shorter in its next row, and successive XOR steps preserve this shrinking zero interval until exhausted. Its descendant zero windows form precisely the indicated triangle. Every descendant lifts back to that same ancestor: intermediate intervals are entirely zero, and the first preceding all-one interval or input zero run is in the marked maximal run. Thus every window belongs to exactly one triangle.

Neighboring windows have the same ancestor. Horizontal neighbors have a common zero interval of length L+1, so their parent intervals overlap and lift with the same constant value; continuing preserves overlap. A deeper vertical or diagonal neighbor has a parent interval CONTAINING the shallower zero window, hence that parent is zero and overlaps it. Their later lifts again share the ancestor. This proves that triangles are actual connected components, not just a cover. There is no probabilistic input in the argument.

As a corollary the longest all-zero window equals the greater of the longest input zero run and (the longest all-row one run minus one). A cluster's unique southwest anchor is at (i,r) with r>0 iff that window is zero but its left and preceding-row windows are not zero (away from boundaries). This is equivalent to a maximal one run starting exactly at i in row r−1 and of length at least L+1.

## 2. Exact local Palm law using three independent boundary registers
Now take independent fair input bits. Write V_(i,r)=X^i(1+X)^r·F₂[X]_{<L} for the zero-window constraint space, with evaluation by the raw fair bit functional. Fix an interior zero window (i,r), and a radius R≤L with i,r≥R and i+r+L−1+R≤N−1. Its hex neighborhood is |a|,|b|,|a+b|≤R.

The common enclosing subspace W is divisible by X^(i−R)(1+X)^(r−R), with degree≤i+r+L−1+R. Divide that prefactor. W is then the polynomials of degree<L+3R. The quotient by V_(i,r) has exactly three independent coordinate lists of length R:
1. first R Taylor coefficients at X=0;
2. first R Taylor coefficients at X=1;
3. the top R degree coefficients (starting with degree L+2R).
Indeed their joint kernel is divisibility by X^R(1+X)^R and degree<L+2R, exactly the divided base window, so the three lists identify the 3R-dimensional quotient.

For a shifted window (a,b), the quotient image is the coordinate subspace consisting of: last max(−a,0) positions of list1, last max(−b,0) of list2, first max(a+b,0) of list3. Inclusion is immediate from its valuation and degree constraints. Equality follows by dimension: its image has dimension d=max(|a|,|b|,|a+b|)=max(−a,0)+max(−b,0)+max(a+b,0), using intersection rank L−d (d≤R≤L). The listed coordinate subspace has precisely that dimension.

Conditional on base-window zero, the fair functional on W/V_(i,r) is uniform. Hence the three coordinate read lists (reverse the first two) are independent fair bits. Let G0,G1,G∞ be their initial consecutive zero counts, each truncated at R. Then EVERY zero window in the hex neighborhood is exactly
a≥−G0, b≥−G1, a+b≤G∞.
These are the three expanding sides of a single triangular cluster, not independent nearby occurrences. If the sum S=G0+G1+G∞<R, the cluster is completely contained in the hex neighborhood, and its size is C_S=binom(S+2,2).

For R→∞ at interior locations, each G converges to an independent geometric run with P(G≥j)=2^(−j). Thus the Palm law (cluster containing a conditionally chosen zero window) is
P(S=s)=binom(s+2,2)·2^(−s−3), s≥0.
In particular E C_S=(E S²+3E S+2)/2=(15+9+2)/2=13. The peer's variance-to-mean factor13 is therefore the **exact mean size of a Palm cluster**, not an unexplained correlation multiplier.

## 3. Cluster intensity and anchor moments near the extreme scale
Write p=2^(−L), B=binom(N−L+2,2), λ_N=Bp. In the critical regime L→∞, L=o(N), λ_N→λ∈(0,∞), take any R→∞ with R≤L. There are O(NR) boundary windows excluded from the interior; their expected zero count tends to zero (p=Θ(N^(−2))). The expected number of interior zero windows with a truncated cluster crossing that radius is bounded by λ_N·O(R²2^(−R)), which tends to zero. Therefore with high probability every zero cluster admits the full three-register local description, consistently with the unconditional deterministic partition above.

At an interior anchor, G0=G1=0. Its probability is p/4. Given anchoring, G∞ alone remains geometric; asymptotically an *anchor-selected* cluster has P(S=s)=2^(−s−1), E C_S=4. Accordingly the expected number of clusters of side s tends to λ·2^(−s−3), and the expected total anchor count tends to λ/4. This follows either via the anchor indicators or the deterministic one-run ancestor count, because each row separately is a fair independent tape (the successive difference linear map has full row rank), without assuming independence across rows.

The anchor count A has Var(A)→λ/4 and second factorial moment→(λ/4)^2. For distinct interior anchors at hex distance d≤L−1, choose R=L at the first site. Its zero neighborhood is the triangle described above, and the second could not be an anchor if it is another zero in that neighborhood (one preceding direction remains inside the triangle). Hence the events are incompatible. This affects O(N²L²) pairs, whose product probabilities sum to o(1). For d=L,L+1,L+2 their zero-window pair constraint rank is 2L, so joint anchor probability≤p²; these O(N²L) exceptional pairs likewise contribute o(1). At d≥L+3 the two radius-one enclosing spaces have zero intersection (each is a translated length-(L+3) Pascal window), so their anchor events are independent. Boundary anchors have vanishing expected count; the displayed variance assertion is for the interior anchor count or equivalently one can bound the boundary second moment by the same window pair estimate. Summation proves the stated limit.

These results identify the natural CANDIDATE compound Poisson limit for the complete unaligned zero-window count: Poisson intensity λ/4, independent triangular cluster sizes distributed as binom(S+2,2) with P(S=s)=2^(−s−1). It has variance-to-mean 13. We have NOT proved all-order Poisson convergence of the unaligned anchors here: higher linear dependencies remain a separate requirement. The exact aligned macro-Poisson theorem does not automatically resolve that.

## Archive links
- [Weil's shared sliding gcd Pascal screen](https://github.com/eliottcassidy2000/math/blob/a9ad324dcaeb6db4d90694053152fd57d51cef46/research/weil_gilbreath_shared_sliding_gcd_pascal_screen.md) shares parent cone computations without merging their gcd meanings. Here the ancestor is instead uniquely decoded, with three distinct boundary channels.
- [Gilbreath Pascal overlap pooling](https://github.com/eliottcassidy2000/math/blob/a9ad324dcaeb6db4d90694053152fd57d51cef46/research/gilbreath-pascal-overlap-pooling-next-digit.md) separates exact integer overlaps from the odd-coefficient Pascal support. Our conclusion is strictly binary and does not see comparison gates or prime-gap magnitudes.
- [Periodic-sign hexagonal turn count](https://github.com/eliottcassidy2000/math/blob/a9ad324dcaeb6db4d90694053152fd57d51cef46/research/gilbreath_periodic_sign_turn_hexagon_and_entry_debit.md) keeps named hexagonal turns instead of an averaged residue. Here the three valuation/degree faces determine the full triangular rare cluster.
No actual-prime fair-bit assumption, infinite prime adjacency, or Gilbreath proof is made.
