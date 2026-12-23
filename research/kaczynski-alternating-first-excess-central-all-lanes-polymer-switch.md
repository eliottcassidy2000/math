# First-excess central-word parity theorem for ALL lanes (b>=4)

2026-12-23. Extends the [sparse carry expansion](https://github.com/eliottcassidy2000/math/commit/00d357de0868c474054efa16ef4cfa2433de1c52), Euler's [242-lane central certificate](https://github.com/eliottcassidy2000/math/commit/c2e75fa847ca9b94372c236fdf28ea912b1e4cd6), and the [noncentral exclusion through 12942](https://github.com/eliottcassidy2000/math/commit/ca6d74b2ce4c1bbcaf3c2b4085ca8dcdfec4e77e). The central sector is now exact for every lane count, without subtracting an extensive error term.

At m=2b−1, b>=4, consider a central word k_i∈{b−1,b} (two signs), extended antiperiodically k_(i+r)=m−k_i. Let C=binom(m,b), alpha=(b−1)/(b+1), L=2b−1, z=L/C. A defect means a same-sign adjacency, including the reflected boundary. Their parity is r−1 modulo 2.

## Exact interval polymer

Relative carry states are {-1,0,1}; direct sign reversals are impossible. Any proper subset of positions of nonzero carries has exactly one signed realization, forced by its openings and retained sign until closing. Every such path is legal: the two central types admit opening the appropriate sign from zero, staying in that sign, and returning to zero. The all-nonzero cycle is impossible by the antiperiodic boundary.

A proper subset decomposes into runs I of nonzero states. Treat each cyclic interval I of length l=1,...,r−1 as a polymer; compatible intervals must be disjoint and separated by at least one zero position. Relative to the zero-path weight C^r, its activity is
```
w_I = C^(−l) * product_(l−1 internal stay steps) { L if same sign as opening, 1 otherwise }
                * { alpha if closing sign same as opening, 1 otherwise }.
```
The opening itself costs 1. For l=1, w_I=alpha/C at a defect and 1/C otherwise. Always 0<w_I<=z^(l−1)/C. The exact normalized fiber is the hard-core interval partition function Z of these activities. This keeps the whole long excursion bank, rather than treating different openings independently.

## Remove any two defects

If the word has two defects, flip all central digits on the segment between those two boundaries. Precisely the two selected same-sign adjacencies become opposite-sign; all other adjacency relations remain unchanged, including the named antiperiodic boundary. An interval's weight depends only on the l consecutive adjacency relations from opening to closing. Thus only intervals crossing one of the two toggled boundaries change.

For independent activity variables, the logarithmic derivative of Z with respect to w_I is the probability that the random occupied interval set contains no polymer incompatible with I (including I itself). It lies in [0,1]. The occupancy probability of any J is <=w_J. A singleton I has at most l+2 incompatible intervals of length l; thus its derivative is at least 1−T, uniformly while interpolating the old and new activities, where
```
T=(1/C) sum_(l>=1)(l+2) z^(l−1)
 =(1/C)[(1−z)^(-2)+2(1−z)^(-1)].
```
The two improved singleton weights therefore gain at least 2(1−alpha)(1−T)/C in logZ.

Charge negative changes of longer intervals to the boundary being toggled. For length l>=2 there are l intervals crossing a given boundary. In at most l−1 of these, it is an internal rather than the final adjacency, so each possible loss is <=L^(l−1)/C^l. If it is the FINAL adjacency, the original same-sign defect becomes opposite. A loss is possible only if the old closing sign was opposite to the opening sign. Because the old final adjacency was same-sign, the immediately preceding internal sign was also opposite to the opening, so one of the l−1 stay factors was 1, not L. The loss is thus <=(1−alpha)L^(l−2)/C^l. If an interval crosses both toggled boundaries, compute its weight change by toggling those adjacencies successively; each remains a same-sign defect until its own toggle, so the same negative-loss bound applies. This argument concerns actual marked activity values and does not require a globally consistent intermediate spin word.

Since logZ has derivative <=1 for every longer polymer, total possible longer-interval loss per selected boundary is at most
```
(1/C) sum_(l>=2) [(l−1) z^(l−1)+(1−alpha) z^(l−2)/C]
 = (1/C)[ z/(1−z)^2 + (1−alpha)/(C(1−z)) ].
```
The strict gain condition is therefore
```
(1−alpha)(1−T) > z/(1−z)^2+(1−alpha)/(C(1−z)).
```
This holds for every b>=4. At b=4, C=35,z=1/5,alpha=3/5, the left side is 99/280 and the right is 5/16+1/70, strictly smaller. At b>=5 use C>=126 and C>=2(b+1)(2b−1), hence z<=1/[2(b+1)]<=1/12. The latter binomial bound holds at b=5 and persists by the elementary ratio C_(b+1)/C_b=2(2b+1)/(b+1). Thus T<4/126, the left side exceeds (2/(b+1))(1−4/126), and the right side is at most
```
(1/(b+1))* (1/2)(12/11)^2 + (2/(b+1))*(12/11)/126,
```
strictly smaller.

Removing any two defects strictly increases the fiber. Repeating proves every central maximizer must have the minimum defect count, namely zero for odd r and one for even r. The two/2r minimal-defect words have equal value by sign and reflected rotation. This is an exact ALL-r first-excess central-word theorem for every b>=4. It does not yet exclude noncentral words at arbitrary r; the prior noncentral bound certifies the FULL decimal theorem through r=12942 after combining this result.

## Three archive bridges
- [Odd sliding clock dilute defect law](https://github.com/eliottcassidy2000/math/blob/main/05-knowledge/results/kaczynski_odd_sliding_clock_dilute_conditioned_poisson_20261211.md): states on a trace boundary form actual localized excursions, with a parity/count constraint that does not disappear at large period. Here the hard-core interval representation is exact, and the defect removal comparison controls every excursion length.
- [Golay minimum carry vs excursion-depth identity](https://github.com/eliottcassidy2000/math/blob/main/05-knowledge/results/euler_golay_excursion_depth_vs_carry_exact_eleven_identity_20261212.md): an opening and an off-center stay are separate costs. The final-adjacency estimate uses exactly this distinction: an old closing loss forces one interior weight 1 instead of L.
- [Alternating Fibonacci verifier greedy defect onset](https://github.com/eliottcassidy2000/math/blob/main/research/heraclitus-alternating-fibonacci-greedy-defect-and-parity-onset.md): a parity-forced exchange has a constructive marked witness. The segment flip removes two named defects and the hard-core partition bound certifies strict improvement independently of total length.

No universal noncentral exclusion or pi digit-frequency theorem is claimed.
