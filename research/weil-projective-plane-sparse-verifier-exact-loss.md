# Projective-plane coalition masks price the whole sparse-verifier loss

The [exact hypergraph reduction](https://github.com/eliottcassidy2000/abstract-structures/blob/e50e6baa42ab2fe11dd8d201c51b10c030b16cbc/abstract-concepts/singleton-sparse-join-hypergraph-exact-deficit.md) turns the worst full-product shortfall at cost 2k+d into M(a)−a, where a=floor(d/2) and M(a) is the largest total nonnegative integer mark with every chosen coalition's total ≤a. The [covering-strength result](https://github.com/eliottcassidy2000/math/blob/d609d3369159faaacb816f674db47851a7db67dc/research/singleton-sparse-join-covering-design-sharp-preservation.md) already shows Fano line masks first fail at defect 4. The result here gives a general projective-plane bound, an eventually exact formula, and a precise maximal-arc criterion at low allowance. Its order-two calculation independently matches [the concurrent Fano-only proof](https://github.com/eliottcassidy2000/abstract-structures/blob/cd8ea0b597949e79bb7c40e8c6bd2a63fd88c2ab/abstract-concepts/sparse-verifier-hypergraph-sharp-transfer.md#exact-fano-budget-at-every-defect).

## The finite-incidence calculation

Let the installed maximal coalitions be the lines of a projective plane of order m≥2. There are v=m²+m+1 points and as many lines, with m+1 incidences on each side and a unique line through each point-pair. Write a=(m+1)u+b, 0≤b≤m. Then

    M((m+1)u) = vu,
    M((m+1)u+b) ≤ vu+(m+1)b−m           (1≤b≤m).

The second bound is attained whenever u≥m−b, regardless of whether the underlying plane supports a maximal arc of degree b.

Proof: the first identity follows on summing all line caps and taking constant weights. If a marking of total W has weight w(P) at P, the sum of the m+1 line caps through P yields W+m w(P)≤(m+1)a. A total W>vu+(m+1)b−m would force every integer weight w(P)≤u, contradicting W>vu. For sharpness, give each of the m² points off a distinguished line weight u+1, and each point on that line weight u−m+b. This is nonnegative for u≥m−b. Every other line has total exactly a; the distinguished line has total at most a, and the sum has the displayed value.

In particular the eventual maximum shortfall is m²u at b=0 and m²u+m(b−1) at b>0.

At u=0, equality for b>0 holds exactly when a maximal arc of degree b exists. Indeed the bound on w(P) gives weights 0 or 1 at equality. If P has weight 1 then the sum through its pencil is W+m=(m+1)b, so every incident line is full. Thus every line is empty or has precisely b selected points. Conversely any such nonempty point set satisfies the displayed equality by counting through any selected point. Counting instead through an *external* point shows b divides m. For terminology and a primary construction in the even Desarguesian case, see [Denniston, Some maximal arcs in finite projective planes](https://doi.org/10.1016/S0021-9800(69)80095-5). The positive-baseline witness above is weighted and does not assert an ordinary maximal arc.

## The sharp shortfalls at orders two and three

For the Fano plane, all three residues are exact from u=0: use the zero marking, a single point, or the complement of a line, respectively, and add uniform u. Hence

    M(3u+b)=7u+(0,1,4)[b].
    max full-product shortfall at d = 4 floor(d/6) + 2 * 1_{d mod 6 is 4 or 5}.

Thus the seven Fano line masks cost exactly two extra units of worst shortfall at residues 4 and 5, and otherwise match the entire 35-triple radius family. At defect four a nonline triple witnesses only a one-unit miss, not the worst two; a four-point complement of a line attains two.

For order three, M(4u)=13u, M(4u+1)=13u+1 and M(4u+3)=13u+9. At the remaining residue, M(2)=4 while M(4u+2)=13u+5 for u≥1. For M(2) the bound 5 would require an ordinary maximal 2-arc, contradicting 2∤3. The four projective points (1,0,0),(0,1,0),(0,0,1),(1,1,1) over F₃ have no collinear triple and attain 4. So an actual low-budget obstruction at allowance 2 disappears once one full baseline layer has been added.

All shortfalls refer to individual sparse covers, and sharpness is in the universal repeated-probe model via four-coordinate blocks. No claim here concerns equality of optimum costs at higher defect, fixed Rule 30 probes, or unrelated prime behavior.

## Replay and typed archive connections

Exhaustive Fano-mark replay for a=0,…,12 returned 0,1,4,7,8,11,14,15,18,21,22,25,28. Independently checked all 8,192 subsets of PG(2,3) at a=2 (largest admissible size 4) and 230 two-level witness controls at orders 2,3,5,7,11.

- [Projective odd-cycle caps](https://github.com/eliottcassidy2000/math/blob/79775b78b7478fdcda1b9d63d25ac763d76136fe/05-knowledge/results/projective_odd_cycle_caps_and_deficit_20261208/README.md) give a literal tournament realization of the line masks at every even plane order: orient a marked directed cycle along each line. The marks matter; using all tournament cycles adds constraints and may reduce the shortfall.
- [Source/sink Fano signature](https://github.com/eliottcassidy2000/math/blob/79775b78b7478fdcda1b9d63d25ac763d76136fe/05-knowledge/results/source_sink_fano_seven_divisors_20261201/README.md) changes the signed orientation masks and hence path counts. In the present calculation all line orientations with fixed incidence give the same answer; it is a deliberately orientation-blind register.
- [Point–line flag-cycle interface for the matroid Z polynomial](https://github.com/eliottcassidy2000/math/blob/79775b78b7478fdcda1b9d63d25ac763d76136fe/05-knowledge/results/z123_connected_rank_cycle_interface_20261127/README.md) contracts a graph incidence statistic to cycle rank. Here the global line average only gives six at order three and allowance two, the pencil bound improves it to five, and the maximal-arc criterion gives the exact four.

## Desarguesian sharpening: one positive layer always suffices

In PG(2,m), take l=m+1−b distinct lines of the family Y=tX+t²Z (t in F_m). No three concur: any point with Z≠0 gives a nonzero quadratic in t, and any point with Z=0 gives a nonzero linear or constant equation in t. Mark each point with u+1 minus the number of chosen lines through it, which is nonnegative for u≥1. An unchosen line sees l incidences with the chosen lines, counting multiplicity, so its total is (m+1)(u+1)−l=a. A chosen line sees l+m incidences, so its total is a−m. The overall total is v(u+1)−(m+1)l=vu+(m+1)b−m, as required. This is valid over every finite field, including characteristic two. Thus the only possible discrepancy from the pencil bound in PG(2,m) is the unweighted-baseline strip u=0. It is also a constructive contrast: low-baseline equality asks for a maximal primal b-arc, but one layer lets a small ordinary dual arc replace it.
