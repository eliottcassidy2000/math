# Two matrix tilings, one clock: what survives if we forget the branch

## 1. The exact square-to-spine dictionary

Take an ordered set of n nodes and a Boolean square B, including diagonal bits. Fix a directed spine p₀→…→pₙ on n+1 vertices. For every i<j among indices 0,…,n−1, attach Bᵢⱼ and Bⱼᵢ to the chord pᵢp_(j+1) of two separate spine tilings. The n diagonal bits tag the n spine arcs: they can record the old graph's loops, but are not alternative directions on a spine already declared directed. This gives

    n² = binom(n,2) + n + binom(n,2).

For the 8×8 chart this is 28+8+28; for 6×6 this is 15+6+15. The same-tiling condition is off-diagonal symmetry. An actual line requires opposite entries complementary, i.e. B+Bᵀ=J+I over F₂. An off-diagonal pair has four possibilities: absent, doubled, forward, reverse. Only the last two are actual line comparisons.

For a smaller subspine, keep a contiguous block of n+1−r vertices. It keeps an (n−r)² square chart with the paired tiles and the (n−r) internal spine marks. The remaining r(2n−r) independent bits belong to the interface. Thus an order n−3 chart uses r=4; if “three smaller” is relative to the original order N=n+1, it uses r=3. Neither smaller chart by itself is an encoding of all n² bits. Deleting noncontiguous spine vertices is different: some old chords become spine comparisons and are not automatically legal.

Changing the node order by a permutation σ permutes diagonal tags and exchanges the two ports of a duad exactly for inversions of σ. This gives a local sheet-swap rule, not a global choice of which triangular sheet to keep.

### Exact distance to a real line

Put S=B+Bᵀ, with zero diagonal. The uncolored graph of S records asymmetric duads. The minimum number of cell edits to any genuine line is binom(n,2)−|E(S)|, since each absent or doubled duad needs exactly one edit. In particular a deterministic n-state clock has at most n such asymmetric duads, so for n≥4 its two tilings cannot already be paired by a line.

A blue line also requires the upper tiling to be fixed by reflected spine reversal. In cell indices this reflection takes (i,j) to (n−1−j,n−1−i). For each orbit of duads, collect the upper bits and the complemented lower bits. They must all become equal; its exact edit cost is the smaller of the number of zeros and ones. With m=binom(n,2) and F=floor(n/2) fixed duads, the distribution of distance to blue over all squares, with diagonal free, is

    2^n (2+2z)^F (2+8z+6z²)^((m−F)/2).

This separates the geometry of a single line from adjacency at the quotient class level. For black, assuming at least one two-duad reflection orbit, the nearest black line costs the uncolored optimum if an optimum is already nonfixed, and otherwise costs two extra flips: force unequal choices at one such orbit. At orders with no such orbit there are no black lines.

## 2. Exact functional-graph fibers after forgetting both sheet choices

For a deterministic board every row has exactly one 1. From it retain the asymmetric graph S and the labeled loop set L from the diagonal. These determine the number of possible boards, including possibilities with hidden 2-cycles:

- Every S-component is a tree or unicyclic; a unicyclic component has no loop and contributes two orientations of its cycle, with all branches flowing inward.
- Each tree has exactly one sink after its hidden successor is erased. If it has a marked loop, that loop fixes the sink. A tree cannot have two marked loops.
- The u unmarked trees must pair off. In each choose a sink, and pair the sinks by bidirectional arcs. A tree cannot host both ends of such a hidden pair.

If these tests pass, the exact labeled fiber size is

    2^(number of unicyclic components) · (u−1)!! · product of sizes of the unmarked trees,

with (−1)!!=1; u odd means zero. Proof: in a tree there are |V|−1 retained arrows and each vertex has at most one outgoing arrow, so just one has no outgoing retained arrow. Once fixed, tree orientation is unique. A unicyclic component has every outgoing arrow already accounted for. This proves the classification, including isolated vertices. The replay checks every candidate (S,L) through n=6 against all n^n maps. It gives 28,610 distinct (S,L) signatures at n=6 from 46,656 deterministic boards.

Over a permutation this reduces to one orientation bit per long cycle and a perfect matching of the isolated vertices left after marked loops. This is why a squared clock, a loop ledger, and a double-arrow ledger see different things.

## 3. Modular arithmetic: row choice as a cycle-swapping theorem

Let f be a permutation of any finite state set and g any second map. Erase the branch labels but retain the union board, where the row holds {f(x),g(x)}. Any permutation selecting one entry in every row is obtained by switching to g on a union of nontrivial cycles of h=f⁻¹g; fixed rows with f(x)=g(x) give no choice.

Proof: if U is the set of genuinely changed rows, the old images of untouched rows are f(U^c). To remain a permutation the new images g(U) must be exactly f(U), without duplicates. This says h permutes U, equivalent to being a union of full cycles. Conversely every such choice works. Thus the uncolored board has exactly 2^c permutation selectors with c the number of nontrivial relative cycles. One labeled row per cycle is sufficient and necessary if the probes label single rows. The other color is the remaining choice; colliding rows are shared.

On every odd modulus m take the accelerated Collatz maps f₀(x)=x/2 and f₁(x)=(3x+1)/2. Their relative map f₀⁻¹f₁=3x+1 is conjugate to multiplication by 3 using y=x+1/2. On the 3-power factor each cycle has y=0; no transient choices can switch. On the prime-to-3 factor q the cycles on the additive-order-d layer have length ord_d(3), and the layer has φ(d) vertices. These give:

| m | nontrivial relative cycles | permutation selectors |
|---:|---|---:|
| 7,21,63,189 | one 6-cycle | 2 |
| 19 | one 18-cycle | 2 |
| 23 | two 11-cycles | 4 |
| 27 | none | 1 |
| 133 | one 6-cycle and seven 18-cycles | 256 |

At 23 the two cycles are exactly the translated square and nonsquare sheets because 3 generates the square subgroup. This uses the same partition as the [Paley–Golay work](../paley_golay_moore_apery_k3_20261207/README.md), but this time each sheet hides one independent choice of branch coloring. At 27, in contrast to 19, a bare branching board identifies the permutation branch uniquely under the promise that one branch is a permutation. This separates the relative 3-clock from the old shared doubling period 18.

A stronger promise recovers more: the board has exactly its two original affine maps as affine selectors. Over odd m>1, two distinct affine rules either never agree or agree on at most m/3 rows (solve their linear congruence). A third affine rule cannot agree with one of two prescribed rules on every row. Mark x=0 to name the original branches: the actual even affine rule fixes it. If both **odd** rails (3x±1)/2 are used instead and gcd(m,3)=1, their relative permutation is translation by 2/3, a single cycle. Then there are exactly two permutation colorings, the global interchange.

## 4. CRT glue is a harmonic projection, not a free tensor product

For two coprime odd moduli the correct colored relation at the product uses the same ε on both components:

    B₀,p⊗B₀,q + B₁,p⊗B₁,q
      = (S_p⊗S_q + D_p⊗D_q)/2,

where S=B₀+B₁ and D=B₀−B₁ are integer matrices; threshold to get Boolean support. Tensoring the unions independently instead adds the incompatible mixed branch choices. On p,q>1 there is exactly one row per side where the branches coincide, so the free tensor adds exactly 2(p−1)(q−1) false arrows, 24 already on 7×3. For r coprime factors the same expansion keeps exactly the even-parity subsets of D factors, with common multiplier 2^(1−r). On three factors the four channels are the all-S term plus three pair interactions. This is why a signed view is indispensable under composition, even when each single modular view is a correct marginal.

The same phase principle appears without branching: the parallel product of cycles of lengths L,M has gcd(L,M) phase components, each of length lcm(L,M), and one initial sequence occupies just one component. For the Fibonacci pair state (u,v)→(v,u+v), the usual path period mod 7 stays 16 on passing to 21 because the 3-clock has period 8. There are eight phase components in the product of those two distinguished cycles. The 8-clock has period 12; joining the 3-clock makes four phase components of length 24. Thus “period stays” does not mean “no new phase choice.”

## 5. The exact limit of what a finite clock certifies

For deterministic B, Boolean, integer, and mod-two matrix multiplication all give the same powers (unique successor). Traces count return states and Möbius inversion gives exact period counts. For branching B, Boolean powers count reachability, integer powers count paths, and mod-two powers cancel even collisions; these are three different data sets. With two colors present, preserve them before composing if their paths need to synchronize.

The odd-modulus Collatz board permits both branches on every row, but every finite **marked** walk of k steps is realizable by positive integers in exactly one residue class modulo m·2^k. The parity word specifies one residue modulo 2^k (the [Bernstein–Lagarias parity coding](https://websites.umich.edu/~lagarias/doc/bernstein.pdf), also by an elementary induction), and CRT combines it with the prescribed mod-m start. This is a uniform finite lift, not an infinite positive-integer lift. In particular k consecutive odd steps force x≡−1 mod 2^k, so least positive starting heights grow at least as 2^k−1, and the infinite all-odd word has the 2-adic start −1. This exhibits precisely the missing carry in the square board: all finite constraints can agree while no single positive integer realizes the infinite itinerary.

These statements give three reusable controls for the earlier number-as-vertex program: preserve the diagonal and reciprocal ledger; keep branch phase under CRT; and separate finite local legality from bounded-start existence. The replay checks the finite fiber formulas and clock tables. For prior study of the ordinary multiplication functional graphs, see [the modular-multiplication graph paper](https://doi.org/10.1080/00029890.2023.2298181).
