# Joint dyadic Gilbreath run law: exact dependence across scales

The [actual-prime parity census](https://github.com/eliottcassidy2000/math/blob/51af190cd81ffcb62a7d0910f55c461e1a6440d9/research/littlewood-gilbreath-dyadic-actual-prime-parity-run-census-1e9.md) notes independence at one lag in the fair-site-bit control. Here is the exact joint law for several dyadic lags on the **same marked block**. It also gives a deterministic exclusion that holds for actual primes.

Let d₁<⋯<d_r be powers of two, let I be an interval of L starting indices, and prescribe a constant bit ε_i for all L edges x→x+d_i with x∈I. Then the prescription is feasible for some site bits if and only if
```
ε_i=0 whenever i≥2 and d_i−d_(i−1)<L.
```
In particular two nested lags cannot both give constant odd runs on the same block if their gap is smaller than the run length. For feasible prescriptions, independent fair site bits give the exact probability
```
2^(−L − Σ_(i=2)^r min(L, d_i−d_(i−1))).
```
There is no probability assertion for actual prime residue bits. The deterministic conclusion does apply to the Gilbreath half-gap depths d_i−1, because their parity is exactly the endpoint XOR, with no binary retirement assumption.

## Proof

The edge graph has vertex set the union of equal-length integer intervals I,I+d₁,…,I+d_r. The number of vertices is L+Σ_(i=1)^r min(L,d_i−d_(i−1)), writing d₀=0. All edges preserve the residue mod d₁. If L≥d₁ each residue strand in I is joined internally by the shortest-lag edges; every outside site joins a marked start. If L<d₁ no two starts share a residue and no outside site can connect different starts. Thus in all cases there are exactly min(L,d₁) components. A consistent assignment on the edges determines all vertex bits up to one free global flip per component, giving the displayed probability.

For necessity, when Δ=d_i−d_(i−1)<L choose x,x+Δ∈I. The two edges at x+d_i meet: one has length d_i from x and one length d_(i−1) from x+Δ. A shortest-lag path joining their starts has Δ/d₁ steps, so
```
ε_i + ε_(i−1) = (Δ/d₁ mod 2) ε₁
```
over F₂. For i=2 the quotient Δ/d₁ is odd, hence ε₂=0. For i>2 the quotient is even. Dyadic gaps are strictly increasing, so if the ith pair overlaps then every earlier pair overlaps. Induction gives ε_(i−1)=0 and hence ε_i=0. For sufficiency, assign each shortest-lag residue strand of I the prescribed ε₁ increment. Its extension to I+d₁ is forced by the shortest-lag requirements. Add the shifted intervals in order. On any overlap with an earlier interval, the congruence between the proposed bits is exactly the same shortest-lag path equation, now using the difference of the corresponding two shifts. The only new constraints are those just derived: all overlapping higher lags give zero, and comparison with shift 0 or d₁ agrees with the parity of the number of shortest steps. If no overlap occurs, choose all new sites by their own prescribed edge bits. This constructs a consistent assignment.

Example: at depths 127 and 255 the gap of the underlying lags is 128. All paired runs of length 30 are feasible under the fair control, and their two complete edge rows are independent even with the same starting primes as marks; once a common block has length 129, a constant run at the larger depth must be even. This separates the small-record range from structural dependence in long simultaneous runs. The mechanism is an endpoint cycle constraint, not a distributional claim about primes.