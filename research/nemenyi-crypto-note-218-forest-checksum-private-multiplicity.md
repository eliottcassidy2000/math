# Uniform private witness law and exact minimal overlap in forest-checksum cube covers

Second pass on [note 218 essential covers](https://github.com/anthropics/crypto-notes/tree/main/notes/000218-cube-essential-cover-size). Consider the restricted forest-equality plus one checksum family, with n signed coordinates x_v∈{−1,1}. For each edge uv of a forest F (no isolates) use plane x_u+x_v=0; its avoidance requires x_u=x_v. Add one arbitrary affine real checksum plane Σ a_v x_v=b. Let c be the number of connected components, e=n−c the number of forest edges.

The planes cover the cube iff b=0 and Σ_(v∈C) a_v=0 for every tree component C. The cover is essential iff, additionally, for every forest edge the coefficient sum of either shore of its deletion in its component is nonzero.

In EVERY essential cover of this form, each of the e+1 planes has exactly 2^c private vertices. Thus total private fraction is exactly (e+1)2^(−e), independent of tree topology and coefficients. Under uniform x, let J be the count of forest planes covering it. Then J~Bin(e,1/2). There is a single checksum choice attaining the pointwise minimum multiplicity M=max(1,J) simultaneously for every vertex. Consequently it minimizes every increasing functional of multiplicity, including average excess multiplicity e/2+2^(-e)−1. The probability of multiple coverage at the optimum is 1−(1+e)2^(−e).

Proof. Avoiding forest planes makes x constant on each tree component. The remaining cube is a c-dimensional sign cube in those component signs. A single affine plane contains all of it precisely when b=0 and all component coefficient sums vanish. The checksum private witnesses are exactly those 2^c points.

A vertex private for a forest edge uv must avoid all other forest planes and must have signs opposite across uv, so its tree is split into two constant shores while every other tree remains constant. There are exactly 2^c such assignments, and the checksum evaluates to ±2 times the coefficient sum of either shore. It therefore excludes all of them or none, and essentiality is precisely nonzero shore sums for every edge. All variables already occur in a forest plane because there are no isolates.

The map from physical vertex signs to component root signs and edge equality signs is a bijection: reconstruct outward from roots. Hence edge violation bits are independent fair, obtaining the binomial J. For any covering checksum, M≥max(1,J) pointwise. To attain equality, choose coefficients for all nonroot vertices as distinct powers of 3 and root coefficients as minus their component sum. Then the checksum equals Σ_nonroots a_v(x_v−x_root(C)). The highest nonzero power of 3 cannot be canceled by lower ones, so the checksum vanishes exactly when every component is constant. This gives the pointwise optimum, automatically essential.

For the optimal essential cover at even n=2s, e=s (a matching), every plane has 2^s private vertices; the usual single equal-weight checksum has extra multi-covered vertices because opposite equal-pair deviations can cancel. Specifically with the matching gauge and opposite coefficient signs in each pair, conditional on J=j its checksum is satisfied with probability C(j,j/2)2^(-j) for even j, zero for odd j. This gives a direct full multiplicity distribution, in contrast to the generic checksum with zero cancellation.

Three roots:
- [Physical span-gauge essential covers](https://github.com/eliottcassidy2000/math/commit/eaffb340c89de115516fb14d8832beaffb354514): exact physical support rather than just checksum rank.
- [Three-leg trace determinant zero-box classification](https://github.com/eliottcassidy2000/math/commit/b435f2e58c7d19654046541ab360782726d50d82): equality classes require all named components.
- [Ordered cycle membership memory](https://github.com/eliottcassidy2000/math/commit/4d02b8adf68667447bde8f8067f44096f8939679): forest sign assignments form a genuine coordinate chart.
- [Hardy's parallel-checksum forest covers](https://github.com/eliottcassidy2000/math/commit/a3f594ebb9a8e2dca75a38bb563da3aa7ff2c751) optimizes number of planes; here the entire multiplicity distribution is optimized after that physical forest is chosen.

Restricted one-checksum family; not a classification of every essential cover.
