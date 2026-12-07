# The staircase survives hexagons; even Collatz clocks remember the carry

This extends the [native Snaky fork graph and joint Ramanujan clocks](../snaky_nineteen_ramanujan_clocks_20261207/README.md), rather than identifying three occurrences of 19 by name. The reported [18-move Snaky upper bound](https://bigospeedrun.com/other/snaky) is a game from the empty board. Everything here about six already-placed stones is a local classification, not a better winning strategy.

## 1. An identical fork graph on square cells and hex-cell centers

The source [Snaky target](https://wcook04.github.io/plectis-atlas/papers/Snaky-in-21-Maker-moves-September-25-2026.html#S1) has axial coordinates S={(0,0),(1,0),(2,0),(3,0),(3,1),(4,1)}. Use the same coordinates on a lattice with axes 60° apart, so the sites are the centers of congruent hexagons, and now allow the full 12-element hexagonal point group. This is a precisely defined hex analogue, not a claim about every choice of hexagonal snake.

The finite search works on the infinite board. Any bare fork with six stones and two different completions has two five-cell witnesses sharing at least four. Translate the first target to S; the second can only be one of the eight or twelve orientations translated to align two chosen cells. In both geometries no distinct targets share five cells, so no five-stone fork (or arbitrarily detached sixth stone) escapes this enumeration. For every overlap of four, take one stone in each of the two remaining pairs, and test all completions of the resulting six stones. This gives the full inventory:

| Metric / point group | Orientations | Four-overlap partners of S | Distinct projected switch contexts | Fork types | Root component |
|---|---:|---:|---:|---:|---|
| Generic oblique, only ±I | 2 | 6 | 5 | 13 | 10 vertices |
| Generic rhombus, besides 60° or 90° | 4 | 6 | 5 | 13 | 10 vertices |
| Unequal rectangular axes | 4 | 8 | 7 | 19 | 10 vertices |
| Square | 8 | 8 | 7 | 19 | 10 vertices |
| Hex centers (triangular lattice) | 12 | 8 | 7 | 19 | 10 vertices |

In the 19-type cases there are 18 double threats and one four-threat staircase; the 13-type cases have 12 doubles and the same one staircase. The native edit graph uses the two leftover pairs as a switch square, projected to fork classes. For the square and hex cases the entire graph is isomorphic even with the root and the seven context squares marked up to permutation: the root lies on one four-cycle, with two single leaves and two length-two arms; the other components are three detached three-vertex paths. In both generic cases two detached paths disappear; the entire rooted component survives. So its return sequence stays 1,6,42,298,… at even lengths, and the previous order-90 clock mod 19 survives all these changes of geometry. The reason the extra rotational placements do not create extra overlap contexts is that a nonparallel overlap of four would need the four intersections of two adjacent long-axis rows in each orientation. These are a unit parallelogram, and in S the short row at x=3,4 sits too far along the long row to contain that parallelogram: the incoming step from the lower row has axial offset 0 or −1 in the hex case, and 0 in the square case. Only parallel-body overlaps need checking. The same distinction holds for the oblique cases in the table.

The four winning coordinates of the shared staircase are (0,−1),(0,3),(1,1),(1,5). Their squared pairwise distances are (5,5,5,16,16,37) in square geometry, but (3,7,7,16,16,43) on the hex centers. **The native switch graph transfers; the metric doesn't.** That is stronger than finding 19 in two catalogs, and weaker than a planar isometry.

## 2. On even moduli the two outgoing arrows are the next carry, not the two branches

Use the accelerated map T(x)=x/2 for even x and (3x+1)/2 for odd x. For an even modulus M=2^a m (m odd, a≥1) the source residue determines its parity exactly. Nevertheless one forward step at the same resolution is multivalued: lifts x and x+M give target residues separated by M/2. The exact single-valued map is from residues modulo 2M to residues modulo M. This is the reverse of the old odd-only clock: there, parity was forgotten but division by 2 was invertible; here parity is known but division consumes a high bit.

By [Bernstein–Lagarias parity coding](https://websites.umich.edu/~lagarias/doc/bernstein.pdf), x mod 2^a is equivalent to the next a parity bits. So the even board modulo M is a skew product of a length-a binary shift with residue r mod m, using the oldest bit b to update r↦f_b(r), where f₀(r)=r/2 and f₁(r)=(3r+1)/2. The new high bit is freely appended. For a=1 this is a 2×m two-sheet board; for m=1 it is exactly the binary de Bruijn graph. Each length-k walk lifts to exactly one residue class modulo M·2^k, but this does not supply a common positive integer for an infinite walk.

### A matrix identity that computes huge even clocks without constructing them

Let B_(a,m) be the integer adjacency of that even board, and let W_m=P₀+P₁ on the m odd residues, counting coincident branch labels twice. For every k≥1,

    tr(B_(a,m)^k)=tr(W_m^k),
    det(I−z B_(a,m))=det(I−z W_m).

A closed walk is a cyclic parity word with a compatible starting odd residue. For any a≥1 the word uniquely specifies its length-a initial parity register, by repeating cyclically; no new independent phase appears. The trace identity gives the determinant identity over the rationals and thus over the integers.

The even carry is not invisible in the **rank**. After j≤a steps the output parity register is the old suffix of length a−j followed by j free bits. The target odd residue is fixed by its prefix. All suffix/residue labels occur because the all-zero prefix uses an invertible map. The row supports are disjoint in these labels, so the exact rank over any field is 2^(a−j)m. For j≥a, factor B^a=RS with R recording the odd residue after the old register is read, and S copying this residue onto all free registers. R has independent columns and S independent rows; S B= W_m S, giving rank(B^j)=rank(W_m^(j−a)). Thus the extra binary levels are genuinely transient matrix modes even while their closed-walk inventories agree.

For the first odd rank drop, W_m=(I+P_h)P₀ in row convention with h=f₀⁻¹f₁=3x+1. The kernel of I+P_h is one-dimensional per even relative cycle in characteristic zero, since values along a cycle alternate and then determine all the inbound trees; odd cycles contribute zero. In characteristic two all cycles each give one. Centering makes h multiplication by 3 and only the prime-to-three factor supplies cycles, so the previous modular divisor-order recipe computes this drop before building any rows.

## 3. The big even modulus: factor 19 is optional for periods and essential for returns

Ramanujan's omitted record is N=293318625600=2^6·3^4·5²·7²·11·13·17·19, with 5040 divisor addresses. The number **5040 itself** is the 19th shared highly composite / superabundant record (counting 1), not N. The [historical account](https://webusers.imj-prg.fr/~michel.waldschmidt/articles/pdf/LegacyRamanujan2013Text.pdf) documents the omission; the [size-price blind spot](../prime19_record_phase_20261205/README.md) is a proved modern explanation for which selectors miss it, not evidence of Ramanujan's intent. The prior [native joint-period note](../snaky_nineteen_ramanujan_clocks_20261207/README.md) has Fibonacci full period 151200 and marked Pell period 37800; both unchanged by removing 19.

N has **six binary carry levels**. Its even-board rank after six steps is exactly 4,583,103,525, its odd part. The relative 3-clock of this odd part has 29,420 even cycles and 15 odd cycles; after removing 19 it has 4,239 even and 15 odd cycles. Thus at step seven the characteristic-zero rank on the full board is 4,583,074,105 (and in characteristic two 4,583,074,090). No N×N array is needed.

For a fixed k-step parity word with s odd steps, write the composed affine branch as (3^s x+C)/2^k. It gives g closed addresses if g=gcd(2^k−3^s,m) divides C, and none otherwise. Summing over the words gives:

| length | even board mod 38 | even board mod N | even board mod N/19 |
|---:|---:|---:|---:|
| 1 | 2 | 2 | 2 |
| 2 | 4 | 10 | 10 |
| 3 | 26 | 29 | 11 |
| 6 | 82 | 811 | 181 |
| 18 | 262180 | 325153 | 321121 |
| 19 | 524801 | 513458 | 512945 |

At length three only the all-odd word detects the removed factor: its equation is −19x=19, so it has 19 addresses on the full host and one without the factor. At mod 38 the all-odd update centers at −1 and multiplies by 3/2=11 mod19, of order 3. On the 19 addresses it has one fixed point and six 3-cycles; those six are actual arithmetic rotations, not the six staircase neighbors. Using the trace Möbius formula, the entire graph has nine primitive length-three cycles on N versus three after removing 19. For length six the counts are 129 versus 27.

The older [19-site hexagon file](../bridge_19_20_21_symmetry_grammar_20261204/README.md) found the word 00010011101 with 2^11−3^5=1805=5·19² and C=5320. On N/19 it has five returning odd addresses; on N it has 95; on 19N it has **none**, since 19² does not divide C. This is a precise micro-to-macro failure: multiplying the host by 19 first gives 19 times as many legal returns, then eliminates them all. Even though the Eisenstein root at 19 lifts to 361, this Collatz word doesn't. The earlier [1,596 address atlas](../moore_1596_hexagon_duality_20261205/README.md) already contains 1596=4·3·7·19 dividing N and Π(1596)=144, and the [gap-six ledger](../six_tutte_collatz_20261116/SIX.md) has the exact minus arrow 13→19. Neither is the new length-three return statistic.

## 4. Hexagonal carry with three nonzero colors

On the Eisenstein integers R=Z[ω], reduce mod the **even ideal** (2). Unlike the Gaussian quotient, this is F₄. Its three nonzero residues have the unit lifts 1,ω,ω². Define a hex Collatz variant: divide by 2 in residue zero, and in nonzero residue r use (3z+ε u_r)/2, where u_r is that chosen unit and ε is ±1. This is integral, agrees with the usual signed rule on ordinary integers, and multiplication by ω rotates the three nonzero residue colors. Negation exchanges the two sign sheets, so the full six-element unit group acts when both sheets are retained. It is not a transitive action of six rotations on the six neighbors of the Snaky staircase; that graph has three distinct pairs.

Successive residue colors give one Eisenstein 2-adic class per word by the same digit-lifting proof (all branch slopes are units mod 2). Mod 2^a the carry graph is therefore the base-four de Bruijn graph, not binary. The odd prime ideal defined by ω↦7 mod19 has norm 19; adjoining it to the 2-ideal gives the 76-site quotient F₄×F₁₉. The integer line mod38 sits in it as F₂×F₁₉. Thus the same norm-19 lattice really does carry both the earlier 19-site hexagon and a larger even clock, with a transparent explanation for the extra residue colors. None of these finite models is a descent proof for Collatz or a strategy proof for Snaky.
