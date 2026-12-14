# Erdős #25: uniform integer-shift control and a joint generic cluster theorem

Start with the [original activation problem](https://www.erdosproblems.com/25), the [scalar translation dynamics](https://erdosproblems.ai/wiki/research/erdos_25/translation_dynamics), and the [seminar's moving CRT anchors](https://github.com/eliottcassidy2000/abstract-structures/blob/c49b18eb09357e5edff3cd761ac3fd8dd6fa55c5/abstract-concepts/erdos25-subpower-moving-crt-anchors.md). The scalar Haar/category dichotomy and integer-shift invariance for the first hit are already known. The refinements below preserve all fixed witness thresholds, keep every periodic chart simultaneously, and give a uniform quantitative estimate at the actual modulus-threshold activation time. The existence question for an arbitrary specified shift remains open.

Let R_m be the residue set at each distinct positive modulus, a singleton or any finite set, and activate at n>=m. With z in the profinite integers, define
```
c_z(n) = # { m<=n : n-z mod m in R_m },
F_(N,k,C)(z) = (1/H_N) sum_(1<=n<=N; c_z(n)>=k; n-z in C) 1/n.
```
Here C is any clopen residue chart and k>=1. The chart is co-moving, so a physical integer translation of the tape preserves this coordinate. All fixed absolute charts can be recovered for any fixed z by translating their finite residue labels. The coordinate k=0 is allowed as well, with the threshold automatically satisfied.

## Uniform translate error: the divisibility-height guard

For integer h>=1 and n>3h, write x=n−h. The old active witnesses at x for center z are included at n for center z+h. If crossing threshold k is new, there is an extra witness m with x<m<=n. Thus x=m−u for some 1<=u<=h. The modulus m belongs to
```
D_(z,u) = { d : −u−z mod d in R_d }.
```
Every proper divisor d of m in D_(z,u) is an old witness: it divides m, d<=m/2<=x, and x-z≡−u−z mod d. Therefore the divisibility height of m in D_(z,u) is at most k; a longer chain would provide at least k old proper-divisor witnesses. Each height level is primitive, so the positions at which this charted threshold changes lie, outside the initial segment n<=3h, in a union of at most hk shifted primitive layers.

Apply the uniform [Behrend bound on a reciprocal sum of a primitive set](https://combinatorica.hu/~p_erdos/1967-09.pdf). A physical displacement by h changes a harmonic partial sum by at most H_h, and a new threshold hit at n>=m has weight <=1/m. Thus for 1<=h<=N/3,
```
sup_z |F_(N,k,C)(z+h)−F_(N,k,C)(z)|
  <= O(k h / sqrt(log log N) + log(2+h)/log N),
```
with absolute constants for large N, uniformly in the board and chart. For negative h swap the roles of the two centers. In particular displacements of size o(sqrt(log log N)) give o(1) for each fixed threshold, uniformly over centers, without a CRT anchor condition. At a fixed displacement and center one can instead use [Erdős's original primitive reciprocal theorem](https://users.renyi.hu/~p_erdos/1935-04.pdf) to get logarithmic nullity of the boundary error.

## Full profile theorem

Enumerate all pairs (k,C), and regard F_N(z) as their vector in the countable product [0,1]^J. Let L be its moving-cutoff cluster set:
```
L = intersection_M closure { F_N(z) : N>=M, z in Zhat }.
```
Then for a comeager set of centers z, the actual cluster set of the single trajectory F_N(z) is *exactly L*. In contrast, for Haar-almost every center, F_N(z) converges to the Haar profile of the unactivated witness counts (indeed each coordinate converges in natural density as well).

Proof of the category assertion: every F_N is continuous, because finitely many moduli and a periodic chart determine each coordinate through N. Take any basic profile neighborhood meeting L and any basic phase cylinder. A moving witness z_N in the profile neighborhood can be moved into that phase cylinder by one of a fixed finite list of nonnegative integer shifts. Apply the uniform translate estimate on the finitely many observed coordinates, choosing a smaller profile neighborhood around a point of L first. Arbitrarily late visits to the original profile neighborhood are thus dense and open in phase. Apply Baire to a countable base of profile neighborhoods and cutoff thresholds. Every actual cluster point automatically belongs to L, giving equality.

For the measure assertion, translation by 1 is ergodic on Zhat, as every nonconstant finite character changes by a nontrivial root of unity. Birkhoff applied to the full, unactivated threshold indicator times the chart bounds the activated upper density. The finite activated prefixes bound the lower density, and their Haar threshold masses increase to the full Haar mass. Countably many applications give a simultaneous result. Partial summation gives logarithmic convergence.

Finally L is compact and connected. For a fixed z the increments of each coordinate between successive cutoffs tend to zero uniformly in z (each step adds one harmonic atom); the same holds in a summable product metric. A subsequential cluster set of a trajectory with vanishing increments in a compact metric space is connected, as disjoint neighborhoods of purported components would force infinitely many points between them. Apply this to a generic trajectory realizing L. Thus generic centers recover all moving-cutoff joint limits, not just their separate maxima; there is no independent freedom to prescribe coordinate extrema from this theorem.

All activation times are exactly the actual moduli throughout. This differs from the seminar's delay-only constructions, which prescribe floors by changing activation. This theorem does not produce a positive excess in any coordinate or show the profile is constant.
