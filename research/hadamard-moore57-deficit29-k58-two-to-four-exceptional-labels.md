# Deficit 29, matching case: exactly 2–4 exceptional low labels

Combines the [forced matching](https://github.com/eliottcassidy2000/math/blob/1411f8575439345beaa19f49e6628c9f36678003/research/hadamard-moore57-deficit29-k58-hole-matching-forced.md) with Riemann's pure-pair correction and Parmenides/Neményi two-clean connector veto. At k=58 any remaining nonempty full-hole obstruction has between 54 and 56 distinct low labels owning at least two pure vertices (a pure hole pair has two singleton owners). Every other low is exceptional. This is a necessary restriction, not a proof of completion.

Notation: U active full vertices, τ the hole matching involution, F ordinary adjacency on U, B low owners, C low holes. Types S=(t,c)=(1,0), M=(2,1). Every x has d_F≥50. Every active vertex has at most one ordinary neighbor of type M because at most one double port is allowed; any M has no such neighbor, as its 57 ports are single.

For a pure vertex v (both v and τv are S) the full/full commutator gives
F[v,τw]−F[τv,w]=−B_vᵀ C_w≤0.
Replacing v by τv and w by τw gives the reverse inequality, so both corrections vanish. Thus F[v,w]=F[τv,τw] for all w, and no pure owner is the missing label of any M. In particular v has at most one nonpure singleton neighbor because their mates are M, and at most one M neighbor.

Two clean full vertices would force all repeated singleton-owner groups to have the same exterior connector, by the exact identity A[z,τx]=H[owner(x),z] for inactive full z and singleton x. To see this, a clean full vertex has zero H row and no low neighbors, and cannot touch U (else the regular commutator forbids the hole at that active neighbor). It must reach each τx by a two-step path via inactive full z. Every z serving one mate of a fixed repeated group serves all mates, which are distinct. Hence for each repeated group the connector is unique; two clean vertices must share it. Two distinct connectors would give a square through the clean pair. At most 57 mates from repeated groups and 58 mates from singleton groups can then exist. But every M has ≥50 singleton active neighbors, and each singleton touches at most one M, so S≥50M. Together with |U|≥1+50²=2501 this contradicts |S|≤115. Hence the number c₀ of clean full vertices is ≤1.

Count surplus low incidences: there are 3192 full vertices, and Σ_full t=58*56−2e(D)=3248−2e(D). Therefore Σ_full(t−1)_+=56−2e(D)+c₀≤57. In particular the number d of active M vertices is ≤57. The number P of pure vertices is ≥|U|−2d≥2387.

A low label is called good if at least two pure vertices own it. At any repeated pure owner i, all mates share the same set of inactive full neighbors, by the singleton commutator. Distinct mates share at most one neighbor, so i has at most one inactive full hole. It has no active full holes by the pure correction identity. The low i's row H sum is 57+d_D(i); among the other 57 lows, d_D(i) direct neighbors cannot be holes. Hence d_D(i)=0 and the number r_i of *other lows within distance two* of i is at most one: exactly 0 or 1 according to whether its sole possible exterior hole exists. Thus good labels are independent in D and have low-distance-two degree ≤1.

## At most four exceptional low labels.

At least P−116≥2271 pure vertices have both their own and their mate's low labels good. Any such vertex v has at most one inactive full neighbor (mate's good label), so d_F(v)≥55. At most two neighbors are nonpure, leaving ≥53 pure neighbors with distinct owner labels (any repeated label would make a square). If g labels are good, v itself owns one, so at least 54−g of those neighbors belong to the bad-label groups (whenever g≤53). Each of the b=58−g bad labels owns at most one pure vertex, each of degree≤57. Therefore
2271(54−g)≤57(58−g).
The inequality fails for every g≤53, so g≥54.

## At least two exceptional labels.

Let J be the undirected graph on the 58 lows with an edge when they are within two ordinary steps. By girth-five counting,
e(J)=e(D)+Σ_{v∈D} binom(d_D(v),2)+Σ_{z full}binom(t_z,2)
≥ e(D)+56−2e(D)+c₀=56−e(D)+c₀.
If b=0, all lows isolated and every J degree≤1, impossible since e(J)≥56 but matching has ≤29 edges.

If b=1 with exceptional label j, all lows are still isolated (good lows have no low neighbors). Good J-degrees≤1, so if a cross pairs good–j occur and u good–good pairs, then a+2u≤57 and a+u≥56. Thus a≥55. Each cross pair has a unique common full neighbor with exactly those two low owners, since the good label cannot share two other lows. All ≥55 such ports are distinct. None is active: an active double port would be M and has a missed low label that cannot be good (pure correction), hence must miss j, impossible as it owns j. Each inactive cross port has exactly two low holes, both good because it is adjacent to j. This forces ≥110 inactive full holes across the good labels, each of which has at most one. Contradiction.

Therefore 2≤b≤4. The exceptional label set is an intrinsic object, not a choice of coordinates. All low edges, all active missing labels, and the overlap surplus beyond a matching must be charged to it. Next target is to retain this small exceptional incidence board and its active matching ties.

Archive mechanisms:
- [THM-896 Kendall–Wei Perron atlas](https://github.com/eliottcassidy2000/math/blob/4a865efe147bcfaf3263c08995ef7c13bd01d66e/01-canon/theorems/THM-896-kendall-wei-perron-atlas.md): compare signed matrices through a positive read (here two opposite inequalities).
- [LRC14 disjoint pair matching scout](https://github.com/eliottcassidy2000/math/blob/4a865efe147bcfaf3263c08995ef7c13bd01d66e/05-knowledge/results/lrc14_j6_disjoint_pair_matching_25_scout_codex_20260729.md): named pairs constrain the remaining occupancy.
- [AMM12592 centered block-profile solver](https://github.com/eliottcassidy2000/math/commit/2310613d467496ff1f587fafea097af72e0830c1): a scalar envelope alone is insufficient, so retain the exceptional pair owners and their actual ports.
These are mechanism transfers, not identifications of the original problems.