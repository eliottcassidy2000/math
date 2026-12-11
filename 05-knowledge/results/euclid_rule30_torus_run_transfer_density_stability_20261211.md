# Exact run transfer and quantitative stability at Rule 30's three-fifths density

11 December 2026. This strengthens [Riemann's density theorem](https://github.com/eliottcassidy2000/math/blob/44d8b2969ae9b7973449702c731a33481f381ae8/05-knowledge/results/riemann_rule30_torus_three_fifths_density_defect_20261211.md) for the periodic sheared/reflected rule F(a)_i=a_(i+2) XOR (a_(i+1) OR a_i).

In a mixed cyclic row pair every zero run of length z with the following one run of length a. The next zero-run length multiset contains, for every pair,

    a-1 + 1_(z=1),     max(z-2,0),

dropping zero lengths. The 000 triples internal to the zero run produce z-2 zeros, bracketed by 100 and 001, whose outputs are both one. The a-1 core starts immediately before a nonsingleton one run, arising from 011 and then 111 triples, with right boundary 110 giving one. The core is absent for a singleton one (its preceding triple is 010). When z>=2 its left boundary 001 gives one; when z=1 the 101 triple contributes an extra zero adjoining the core (or alone when a=1), with output one just to its left (110 or 010). These cases account for every zero output. An empty list means an all-one output. This formula matched all 65,504 mixed words on cyclic rings through length 15 in a literal replay.

On a nonzero periodic torus all rows are mixed. Write S for the total number of singleton zero runs and E for the sum of lengths past two in long zero runs. Riemann's exact area deficit is D=S+3E=3·area−5·ones. Call a site bad if its zero run has length other than two, or its one run has length other than three. Then

    bad sites <= 6S+8E <= 6D.

Bad zero sites cost at most S+3E. The total number of singleton one runs is at most S+E: the change in the number of zero runs is minus the number of singleton one runs plus the number of z>=3 runs and the number of pairs (z,a)=(1,1). Sum across time. One runs of length two either produce their own singleton zero run at the next tick or consume a distinct singleton zero in the current row. They contribute at most 4S sites. Finally each a>=4 contributes at least a-3 to the next row's E, and a<=4(a-3), hence at most 4E sites. The all-zero torus also satisfies the inequality if every site is declared bad.

If density is 3/5−delta, the probability (uniform starting cell) that a width-L length-H time rectangle differs from every translate of the 11100 wave is at most

    min(1, 30 [L+2(H-1)] delta).

Indeed every all-good interval is a substring of repeated 11100, and the first-row dependence interval for the rectangle has L+2(H-1) sites. A union bound over the bad sites proves the estimate. Therefore any sequence of tori with densities approaching 3/5 converges locally in distribution to the uniform phase of that wave (the five phases are equally likely by space-translation invariance). This is quantitative local rigidity, not a uniform density gap or a physical single-seed claim.
