# Seven weighted directions, 144 total: the Fibonacci price of the fifth binary digit

This extends the [unit-weight and unrestricted support thresholds](./first-25-farey-repair-sharp-digit-threshold-1440.md) to determine the smallest weight cap and smallest total weight at the minimum possible support. All weights are positive integers. A direction with weight w contributes w for each matching initial digit of the trial path, truncated at the chosen depth. The first split has p+1 directions and all subsequent splits have p.

## The sharp weight threshold at minimum support

A depth-h subtree includes its own bucket as the first scored level. Write O and P for its minimum scores at h−1 and h. Call it active if P>O. At h=1, activity requires a positive mark and the least mass and old score are m₁=1 and O₁=0. At h=2, all p child buckets must be nonempty, so m₂=p and O₂=p, achieved by p unit marks.

In general, at least one child minimizing the old score must itself be active; indeed every old minimizer must be active. For h≥2 all siblings must be nonempty, since an empty sibling is an unchanged minimizing branch. Thus minimum support is 1+(h−1)(p−1), and at that support there is one recursively minimum-support active child and p−1 singletons. At h≥3, each singleton child has old and new score equal to its own weight: after paying the bucket weight one can immediately choose an empty grandchild. A singleton must then weigh strictly more than the active child's old score, else it keeps the old minimum unchanged. With z=O+1 the exact minimum recurrences are

    m₁ = z₁ = 1;  m_h = m_(h−1) + (p−1) z_(h−1);
    z_h = m_h + z_(h−1).

These formulas also give h=2 directly. They are simultaneous lower bounds, attained by setting every singleton weight to z_(h−1) and taking the optimal child. The resulting subtree increases precisely by 1. Equivalently z₀=0 and z_h=(p+1)z_(h−1)−z_(h−2).

At full depth d≥2 there are p+1 first-level buckets, so minimum support is 1+(d−1)(p−1)+p. It consists of a depth-d active subtree and p singletons, each of weight at least z_d. Thus z_d is the least possible weight cap at minimum support, and the least total weight there is m_d+p z_d=z_(d+1). Equality in total forces the minimal spine weights, up to the choice of path and sibling labels. At d=1 the same cap and total follow directly by occupying all p+1 directions.

## The binary case and the two scales

For p=2, z_h=F_(2h) and m_h=F_(2h−1), with F₀=0 and F₁=1. At d=5 the minimal seven-ray bank needs cap **55** and total weight **144=F₁₂**. The unit-weight optimum instead takes 48 distinct marks. Explicit paths at depth five (first digit ternary, following digits binary):

| Path | 00000 | 00001 | 00010 | 00100 | 01000 | 10000 | 20000 |
|---|---:|---:|---:|---:|---:|---:|---:|
| Weight | 1 | 1 | 3 | 8 | 21 | 55 | 55 |

The optimum prefix costs at depths one through five are 34,47,52,54,55, respectively. One way to replay is to enumerate the 3·2^(d−1) paths and sum weighted prefix occupancies. The two large singleton root branches both cost 55 by themselves from depth two onward.

On this same minimum-total weighted stencil, changing the determinant scale from 144 to 1440 doubles the binary factor in the repair cost, leaves the ternary factor untouched, and multiplies by 5^m, where m is the least of the six mod-5 occupancies. Here the sharp maximum is m=2: to do any better both unit weights would have to avoid occupying a direction alone, but covering six directions with seven rays permits only one double occupancy; pairing the unit weights yields exactly 2. CRT realizes the assignment, so the maximum cost ratio on this exact stencil is **50**, not the unweighted 625. The projective directions can be chosen by the CRT construction of the predecessor note, fixing two differently labeled branches as the coordinate axes.

The [Collatz 144/1440 twin-reflection report](./collatz-0110-twin-reflection-144-1440-prefix-descent-density.md) sees the same extra binary and mod-5 registers, but that report does not itself optimize a weighted path. Here the otherwise independent Fibonacci occurrence of 144 comes from keeping a single live spine and forcing its rivals above it; it is not a Collatz descent estimate.
