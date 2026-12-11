# The fourteen symmetry types of the five-color K7 obstructions

The [exact K7 census](https://github.com/eliottcassidy2000/math/commit/7a3ad02869a769b56c59d36e93b2365b9c73b6d1) shows that every uncolorable Z/5 gain chart contains a balanced K6. This collapses the exceptional symmetry dictionary from 5^15 normalized arrays to **14 types** under vertex relabeling, vertex gauges, and nonzero global scaling.

## Apex row normal form

Pick an omitted vertex whose complement is balanced and gauge all edges of the complement to zero. The remaining gains are a row of six forbidden-color offsets, one at each core vertex. Relabel the core: only the multiplicity vector m on F5 remains. Changing the apex gauge translates all offsets, and global scaling dilates them. Thus the equivalence for a uniquely marked apex is exactly the affine action AGL(1,5) on weak compositions of 6 into 5 parts.

There are two ways the marking can be nonunique. A constant row gives the fully balanced array, so all seven deletions work. If a second deletion works in a nonconstant row, deleting that core vertex must leave its five remaining offsets equal; hence the row has multiplicities 5+1. Then exactly two deletions work. Equivalently the whole gain chart is gauge-equivalent to one nonzero edge, and exchanging ends only negates its gain, absorbed by scaling. Thus forgetting the apex adds no further identifications beyond the affine orbits. Every other row has a unique apex.

Burnside: the identity fixes 210 weak compositions; four nontrivial translations fix none (total 6 is not divisible by 5). The five affine involutions have cycle structure 1+2+2 and each fixes 10 compositions. The ten other affine maps have cycle structure 1+4 and each fixes 2. Hence (210+5·10+10·2)/20=14.

## Counts and why a second port matters

The raw partition profiles do not distinguish the fourteen types: 4+1+1 splits into two affine orbits, 3+2+1 into three, and 2+2+1+1 into two. This is dictated by ratios of differences at the remaining ports after one or two colors are fixed. For an orbit of multiplicity vectors of size r, its number of normalized labelled charts is

    7 r (6! / product_i m_i!) / (5 a),

where a is the number of admissible apex marks (7, 2, or 1). Choose the apex, distribute the entries over the labelled core, divide by the five apex translations, then forget the mark. These exact chart counts sum to 21,785.

For an arbitrary odd prime q, this gives the symmetry count **of the balanced-clique obstruction family** without assuming it is the only obstruction on K_(q+2). The number of classes is

    [ binom(2q,q−1)
      + q sum_(d|q−1,d>1) φ(d) binom(floor((q+1)/d)+(q−1)/d, (q−1)/d) ]
      / [q(q−1)].

Indeed a nontranslation affine map with multiplier order d has one fixed point and (q−1)/d cycles of length d. After choosing the counts on those cycles with total at most floor((q+1)/d), the fixed point absorbs the residue and gets a determined nonnegative count. Translations have no fixed composition because q∤(q+1). The five-color census supplies the only exhaustive converse used here.
