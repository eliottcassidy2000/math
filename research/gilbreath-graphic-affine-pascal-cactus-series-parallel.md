# Graphic Pascal traces: a cactus product and a series-parallel decoder

[Shannon's graphic affine decoder](https://github.com/eliottcassidy2000/abstract-structures/blob/75539c0fd2f5053a118000f8531ac8e5fc85f631/abstract-concepts/affine-pascal-graphic-tjoin-and-permanent.md) identifies a report with a forest whose components each contain an even number of marked vertices T. Counting all reports is hard even with a simple Eulerian bipartite carrier, but **series-parallel gluing** is tractable, and edge-disjoint cycles give a closed product. The input graph here is the succinct representation, not the expanded Boolean strip.

## Cactus product

Let G be a finite loopless cactus (cycles are edge-disjoint, possibly meeting at vertices) and assume each graph component contains an even number of marks; otherwise the enumerator is zero. Fix any edge set J with odd vertex set exactly T, found by bottom-up parity on a spanning forest. Let b_1,b_0 count its included and excluded bridges. For each simple cycle C put l_C=|C| and r_C=|C∩J|. Then, writing z for a physical edge read, the entire trace polynomial is

    z^b_1 (1+z)^b_0 ∏_C [z^r_C (1+z)^(l_C-r_C)
                        + z^(l_C-r_C) (1+z)^r_C - 2 z^l_C].

In particular the smallest report degree is b_1+∑_C min(r_C,l_C−r_C); its coefficient is 2 to the power of the number of balanced cycles (2r_C=l_C). The answer is independent of the choice of J. At z=1 each cycle supplies 2^(l_C−r_C)+2^r_C−2, the same two-complement budget as the [reflected pair stencil](https://github.com/eliottcassidy2000/math/blob/5918673ceba1d9dd3ae5014bb8ff73164291841f/research/gilbreath-reflected-pascal-affine-matroid-trace.md), now as a literal forest-counting factor.

**Proof.** A forest supports at most one T-join: the difference of two joins is an even subgraph, and a forest contains no nonempty even subgraph. It supports one exactly when all its tree components have even T-parity, by leaf elimination. All joins in G differ from J by sums of simple cycles. Such cycles use disjoint edge sets, so these flips choose one of the two complementary requirements on each cycle independently. A forest must take a proper subset on every cycle. Supersets of the two complementary requirements are disjoint after ruling out the full cycle, which subtracts one z^l_C in each branch. Unused bridges may be included or omitted freely. This proves the polynomial. Direct exhaustive checks compare every coefficient for all 128 feasible mark sets across two seven-vertex cacti (a triangle and square joined by a bridge, and two squares sharing a vertex).

## Six-state transfer beyond edge-disjoint cycles

For a graph supplied as a two-terminal series-parallel expression, polynomial-time counting still holds, with full coefficients. At each subexpression terminals s,t are distinct. Track a forest's partition on those terminals, with one parity bit per component that meets a terminal. These bits count marked **internal** vertices in that component. Require every terminal-free component to have even parity; no terminal mark has yet been counted. There are just four separate states and two joined states. A single edge supplies weight 1 in the separate state (0,0), and weight z in the joined state (0).

* **Parallel:** identify like terminals. Reject exactly when both children join s to t: their two distinct s-t paths then form a cycle. In any other case merge the component classes according to the identifications and add their bits by XOR. No terminal becomes internal.
* **Series:** identify the right terminal of the first child with the left terminal of the second as x. There is never a cycle across the two child graphs meeting at just x. XOR the bits in the identified component and add the mark of x exactly once; if its component now touches neither retained terminal, reject it if odd and otherwise discard its bit.
* **Finish:** attach the marks of the two final terminals to their components and keep only even parity.

Each state transition multiplies the two polynomial weights and sums contributions to the resulting state. Each physical forest has a unique edge-disjoint restriction to the two children; the only cycles or newly closed components possible are exactly those tested above. This proves the recursion. Using ordinary polynomial multiplication, the running time including full coefficients is polynomial (and coefficients have O(|E|) bits). Disjoint components multiply. This is an explicit tractable subclass of the general hardness, not an algorithm for arbitrary graphic input.

## Three archive tracks

- [Dyadic Pascal reserve blocks](https://github.com/eliottcassidy2000/math/blob/8c4d6430a484dd69a17f6076cb296598acbee531/research/gilbreath-pascal-reserve-full-law-at-dyadic-codimension.md) factor when a parity correction cannot span blocks. A cactus factors on edge-disjoint cycles even when the cycles share physical vertices.
- [Quaternion marked-height cutoffs](https://github.com/eliottcassidy2000/math/blob/a8e1b36ad676f17b0eaf27ab31e7a7229c17dd97/research/quaternion-dyadic-approximation-height-fermat-norm-cutoff.md) separate the first attainable height from a count at that height. Here only balanced cycle factors double the first coefficient, whereas the full count has more parameters.
- [Exact Dedekind block energies](https://github.com/eliottcassidy2000/math/blob/5a9d54beee26e2603fa3c9dec5ad5bf34b5e762d/research/dedekind-grh-one-board-per-dyadic-epoch-exact-block-energy.md) compress a finite interface without shrinking the underlying input. The six states likewise offer exact gluing, not a claim about the actual prime-gap triangle.

No reduction of the integer prime wall to a cactus or to bounded-terminal gluing is known here.
