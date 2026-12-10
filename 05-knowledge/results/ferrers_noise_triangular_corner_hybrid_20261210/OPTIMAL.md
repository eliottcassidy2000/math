# The transport constant is the unrestricted square-log refresh optimum

Fix Q and α>1. Let K_n be the smallest number of entries whose deterministic independent refresh makes the correlation of the diagonal-fixed Ferrers correction at most n^(−α), and set H=(α−1)log_Q n. Then
\[
\lim_{n\to\infty}\frac{K_n}{H^2}
=C_*=\frac12-\sup_{\gamma}\int_{[0,1]^2}
       \left(\gamma-1+\sqrt{1-\gamma}\right)\,du\,dv,
\]
where 0≤γ≤3/4, each row integral is at most u, and each column integral is at most v. The supremum may equivalently be taken over symmetric profiles. The [certified prices and construction](TRANSPORT.md) place C_* between **0.3441655 and 0.344333**. The variational formula is exact for unrestricted locations of the refreshed entries; unlike the earlier upper bound, the lower bound imposes no nested, rectangular or independent-designed shield geometry. The same leading coefficient holds if arbitrary independent refresh probabilities are allowed and cost is their sum.

## 1. The spectral lower bound forces true unions, not just degree sums

Use the [exact trimmed spectrum](https://github.com/eliottcassidy2000/math/blob/ec1415bde87655dfe7c26c1ca3b52ad1071b1ad5/05-knowledge/results/shannon_ferrers_trimmed_spectrum_and_triangular_noise_shield_20261210.md). A nonempty rectangle occupying two rows pays its exact positive mass; it is unaffected by the single-row corrections. A set of K=O(H²) refreshes is enough by the earlier shield upper bound, so assume this for the lower bound.

Take early rows r<s≤H and let N be the union of their erased neighborhoods. Pick the first pivot i>s not in N. Its delay is at most |N|+1, and all skipped columns before i were already in N. Keep exactly the two specified rows in the pivot prefix. Suppress every erased column for those rows beyond i, and keep a designated untouched tail column (one exists since i+K=o(n)). This gives a two-row support of positive mass with no erased entries. Before dividing by V_n≈n its probability is at least a constant depending on Q times
\[
Q^{-i+2-|N\cap(i,n]|}\ \ge\ Q^{-s+1-|N|}.
\]
Consequently correlation at most n^(−α) implies |N|≥H−s−O_Q(1), **with union size itself in the exponent**.

For two late columns with reverse depths r<s, take the pivot to be the column of depth s. It supplies that column, and keep the other specified column as the unique kept tail column. This costs a factor comparable to Q^(-s). Suppress the union of their erased predecessor rows, and keep two designated unaffected rows strictly before the pivot; again n−O(H²) choices are available. This gives their reflected union bound ≥H−s−O_Q(1). There is no need to infer the column constraint by assuming that transpose preserves every finite one-row boundary correction.

## 2. Local averaging preserves both individually necessary pair constraints

Partition the first floor(H) rows and last floor(H) columns into M depth blocks of equal limiting size Δ=1/M, reversing depth so that their lower demand endpoints are u_i=i/M and v_j=j/M. Keep M fixed while n grows. Let p_ij be the erased fraction in the corresponding inner block. Let a_i be the average number of erased entries into columns outside the last H, per row in row block i, divided by H. Define b_j similarly for columns. The three disjoint regions cost at least
\[
\sum_{ij}\Delta^2 p_{ij}+\sum_i\Delta a_i+\sum_j\Delta b_j+o(1)
\]
in units H².

Within row block i choose a uniform distinct pair. At one column, write x for its erased fraction within the block. Its chance to be in the union is 2x−x²+x(1−x)/(m−1) where m is the row block size. Summing the last correction gives at most the mean row degree divided by m−1, which is O_M(1), not O(n/H): use K=O(H²) to bound total degree in the block. This error is o(H). On outside columns, simply use the sum of the two degrees. On each inner column block, Jensen's inequality for 2x−x² bounds its average from above by 2p_ij−p_ij². Since all selected pairs individually obey the union bound, dividing by H gives
\[
2a_i+\sum_j \Delta \gamma_{ij}\ge u_i-o(1),\qquad
2b_j+\sum_i \Delta \gamma_{ij}\ge v_j-o(1),\qquad
\gamma_{ij}=2p_{ij}-p_{ij}^2 .
\]
This is the essential two-axis passage: average within thin blocks of the *same physical erasure set*, and use concavity on the opposite axis. It keeps the simultaneous overlap penalty that a total degree estimate loses.

## 3. Trim the finite relaxation without increasing cost

Take the lower limit in n at fixed M, and use finite-dimensional compactness. Eliminating a_i,b_j by their least permissible values, the lower bound on cost is the minimum of
\[
\int P(\gamma)+
\tfrac12\int(u_i-G_i)_++\tfrac12\int(v_j-G'_j)_+,\qquad
P(g)=1-\sqrt{1-g},
\]
where γ is a step grid in [0,1] and G_i,G'_j are its row and column sums. The integrals on the axes use the step demands u_i,v_j.

First trim all γ>3/4 to 3/4. The inner cost saved is at least the removed mass, since P'≥1 there; both outer deficit costs together rise by at most the same amount. Next trim any overfilled row down to its cap. This saves at least half of the removed mass since P'≥1/2, and the column penalty increases by at most half; the row's own penalty stays zero. Then trim overfilled columns in the same way, which cannot re-overfill a row. The resulting cost is no larger. Now the two positive parts disappear and the objective is exactly
\[
\tfrac12-\tfrac{1}{2M}-\int(\gamma-P(\gamma)).
\]
The step row caps are bounded by the true continuous demands u and v, so the final integral is at most the supremum defining C_*. Taking M→∞ proves the lower bound. No randomization or structural model was assumed on the original erased set.

## 4. Match the upper bound via the same profiles

For completeness this uses [the unequal-profile union identity](https://app.slack.com/archives/C0CR5PHT4LR/p1796943667450249): for probabilities p,q, their union equals the average of 2p−p² and 2q−q², plus (p−q)²/2. Thus the overlap construction works for any feasible step profile, not just those with monotone deficit. Realize the inner profile by independent erases of rate P(γ). In disjoint long thin outside strips distribute the remaining row and column deficits uniformly so that they cost half the residual union demand on each axis up to o(H²). Slight depth slack ensures simultaneous pair coverage by concentration. The exact trimmed spectrum and an independent matching of O(log n) entries eliminate the interior mass, as in [the shield calculation](TAPER.md). This yields a deterministic realization with the indicated cost and target correlation.

Step profiles with caps at the left block endpoints approximate the supremum. To see this without regularity assumptions, shift any feasible profile by one grid cell toward larger u and v, filling the new lower strips with zero. The lost integral is O(1/M), and each new row/column sum is at most its demand minus 1/M wherever it is nonzero. Block averaging now obeys the left-endpoint caps and, by concavity of γ−P(γ), does not reduce savings. Optimize at fixed M and then take M large. This supplies the matching upper bound and the asserted limit.

Finally, if independent refresh rates of total cost k+θ attain the target, round two fractional coordinates at a time. The retained loss is convex along the exchange direction by its nonnegative Fourier support weights, so round to an endpoint without lowering loss. At most one fractional coordinate is left, which can be rounded up at cost at most one. Therefore the leading coefficient for fractional independent refresh is the same.
