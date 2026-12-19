# Sharp worst-case projective cut costs in a tame cyclic lattice

[Euler's tame stable-lattice reduction](https://github.com/eliottcassidy2000/absolute-shtuka/blob/851d9489a1ce7ba6edbbfea2220c96c8549967b1/research/euler-tame-stable-lattice-projective-cut-optimization.md) makes the primitive scalar phase a cut on a circle of e Smith residues. The worst case over all rank-r residue multisets has a closed answer. Put g=gcd(r,e). Then
    max over boards of minimum determinant depth = [r(e−1)−e+g]/2,
    max over boards of minimum spread           = e−ceil(e/min(r,e)).
A balanced residue sequence realizes both worst cases simultaneously, although the two minimizing cuts for a particular unbalanced board need not agree.

## The determinant obstruction is an exact congruence-average bound

Write m_c for the multiplicity at residue c mod e, and S(c)=Σ_j ((s_j−c) mod e), using representatives 0,…,e−1. The minimum over all cuts occurs at an occupied residue: moving an unoccupied cut one step ahead decreases S by r until an occupied site is reached. At an occupied minimum, S is the primitive determinant depth. The average over the e cuts is r(e−1)/2, and
    S(c+1)−S(c) = −r + e m_c.
Thus the e costs modulo e run through exactly e/g values spaced by g, each repeated g times. If s is the minimum, then above s the costs in these classes are at least s,s+g,…,s+e−g, with equal multiplicities. Hence average ≥s+(e−g)/2, proving the bound.

For equality choose
    m_c = floor(r(c+1)/e) − floor(rc/e),    c=0,…,e−1.
Then the same recurrence gives S(c)=S(0)−(rc mod e), so its range is exactly e−g and the average-minimum gap is exactly (e−g)/2. In fact equality characterizes the balanced sequences up to rotating the circle: if the bound is attained, every S(c) is the least representative above the minimum in its residue class; start at a minimizing cut and the recurrence recovers this floor-difference multiplicity pattern (a rotation of the version whose range begins at the maximum). This uses the labeled circular phases, not a continuous approximation.

## The spread bound and compatible extremizers

For k occupied residues the largest circular gap is at least ceil(e/k); cutting there gives primitive spread no more than e−ceil(e/k). Since k≤min(r,e), the stated universal maximum follows. If r≥e the balanced sequence occupies every residue. If r<e its r occupied residues have neighboring gaps floor(e/r) or ceil(e/r): they are the successive integer positions at which floor(rc/e) increases. In either case it realizes the maximum spread as well.

For example an even e and rank two have worst determinant/spread e/2, attained by antipodal marks. In tame quadratic rank r the worst determinant cost is floor(r/2), whereas any nontrivial residue mark already makes the spread one. The [wild quadratic sharp examples](https://github.com/eliottcassidy2000/math/blob/2182294c7c49a6513b2225e12f6d1b0db75ba442/research/ramified-marked-projective-descent-trace-different-phase-hull.md) use the full different in rank two and do not follow from the tame residue calculation.

The [balanced modular clock](https://github.com/eliottcassidy2000/abstract-structures/blob/main/atlas/2026-12-12-shannon-marked-reads-and-common-witnesses.md), [one common phase across overlaps](https://github.com/eliottcassidy2000/abstract-structures/blob/main/cards/kaczynski-observation-gluing-atlas.md), and [retaining residue identity rather than aggregate width](https://github.com/eliottcassidy2000/abstract-structures/blob/main/atlas/hardy-cross-session-index.md) are the archive routes. This only optimizes the stable totally tame model with the character-projector hypotheses of the linked result.
