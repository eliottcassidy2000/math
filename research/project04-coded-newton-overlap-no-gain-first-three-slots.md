# Coded overlap cannot save rank through the first three Farey slot classes

The [several-read disjoint theorem](https://github.com/eliottcassidy2000/math/blob/f6d4ff7a2dc852ae8be033d8b3eb959d4cd39a98/research/project04-farey-tags-optimal-several-newton-reads.md) optimizes disjoint assignments. Allow a factor to appear in arbitrarily many numbered Newton reads and, within a read, at arbitrarily many permitted tags. For the equal native degree d companion model, disjoint assignment remains optimal for **all g names covered by the marginal slots of costs 1, 2, and 3**. This covers generic overlap, not just an overlap graph of any specific kind.

## Reduce to a weighted subset-sum code

A channel is a pair (read, fractional tag). Its cost per unit multiplicity in native rank units is the denominator b after the chosen ramification. Write each factor's column as its nonnegative integral multiplicity vector across all channels, with each entry charged that channel's b. Injectivity for all labelled depths requires distinct subset sums of the g columns: give the factors in a subset valuation zero and all others valuation one. Equal sums then give identical slope records at both depths. Conversely injective subset sums decode the set of names at each integral depth, and the unassigned names at infinity. Thus this condition is exact for Newton slope data.

Let B,C,H be the numbers of channels of cost one, two, and three, respectively, across all the numbered reads. In a hybrid window of effective length L, these are respectively M times the numbers of rationals of reduced denominator 1, 2 and 3 in [0,L], where M is the number of reads.

Let u be the number of columns of cost one, v of cost two, and S the total rank divided by d. Since two equal columns collide, u≤B. All other columns have cost at least two, so S≥2g−B.

For cost two there are three types: a single unit in a cost-two channel (at most C), a double in a cost-one channel, or two units in distinct cost-one channels. Regard the last type as edges of a simple graph on the B cost-one channels, and mark the u vertices having unit columns. Then:
- A component has at most one marked vertex. The signed alternating sum along a path between two marks can be cancelled by the two unit columns, giving a forbidden zero relation with coefficients in {−1,0,1}.
- No even cycle is allowed, by its alternating edge relation.
- All odd cycles are vertex-disjoint. A graph with no even cycle cannot have two cycles sharing at least two vertices: their union would contain a theta graph, whose three cycle lengths cannot all be odd. If two odd cycles share just one vertex, each admits alternating sum equal up to sign to twice that coordinate; subtracting the edge-disjoint sums gives a forbidden relation.
- A double column is forbidden at every vertex on an odd cycle, since the alternating cycle sum gives exactly that double column.

If the graph has c components and z cycles, it has B−c+z edges (the cycles are vertex-disjoint, so deleting one edge from each gives a forest) and at most B−3z double columns. Since c≥u, this proves `u+v ≤ 2B+C`. Consequently
```
S ≥ max(g, 2g−B, 3g−3B−C).
```
The last bound follows from S≥3g−2u−v. This argument only uses relations with coefficients 0,±1, exactly the ones forbidden by distinct subset sums; an ordinary real-rank comparison would miss the graph distinction.

## Exact range and scope

Disjoint binary assignments supply B first slots of cost one, B+C slots of cost two (second copies in cost-one channels plus first copies in cost-two channels), and H slots of cost three. Buying them in this order attains the displayed lower bound throughout
```
g ≤ 2B+C+H.
```
Thus every name in the first three cost classes is optimally handled by disjoint reads even against general coded overlap. For the full fractional window with integer ramification E and M reads, B=C=ME, H=2ME, so the exact no-improvement range is g≤5ME. The result concerns total rank, not coded overlap beyond that range or optimization of peak read rank. It does not assume the factor names can be recovered if they were erased before preprocessing.
