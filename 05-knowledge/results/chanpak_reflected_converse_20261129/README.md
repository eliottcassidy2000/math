# Choosing a reflected word and pairing the black lines

**PROVED with finite-exact inputs.** The minimum exterior feedback size for a one-arc crossing \(8127\to8129\) is exactly one. Here the exterior is what remains when the endpoints of the flipped arc are removed, and its feedback size is the minimum number of further sites whose deletion leaves it transitive. The same witness attains a second sharp minimum: every such exterior has at least **five directed triangles**, and all five in the witness pass through the removable site. The lower bound reduces arbitrary size to nineteen finite lists of strong components, plus the transitive case. Twelve is the smallest order attaining the five-triangle minimum. The 11-to-13 pair at order five points to the missing choice: a rotating triangle in the exterior can preserve an exact gain of two under two independently chosen flank words. [Twelve-site certificate](ARBITRARY.md) · [All-orders inverse](CENTRAL.md) · [Triangle construction](PENTAGON.md)

## The five-vertex quotient

![The paired black and blue line layers on the same labeled classes](five_vertex_quotient.svg)

The node labels give tilings; a non-self-converse node combines two classes. The two nine-tiling nodes are distinguished by their blue counts. The diagram shows both layers of the same graph. Each black line shown represents a pair of reflected complement lines, including the loops. Counting a loop once as a line and twice toward its degree gives the following exact split.

| Endpoints of a paired black line | At five vertices | At six vertices | At ten vertices |
|---|---:|---:|---:|
| Two mixed self-converse nodes, allowing a loop | 6 | 5 | 38,616 |
| One mixed node and one converse pair | 6 | 78 | 33,272,680 |
| Two converse-pair endpoints | 0 | 157 | 17,146,295,744 |

The full census includes all intermediate orders. For uniformly sampled paired black lines, the log base two of the probability of a mixed endpoint is \(-n^2/4+(n/2)\log_2 n+O(n)\). Both mixed endpoint types persist even as almost every paired line has two converse-pair endpoints. An alternating polygon of the two reversing involutions gives a further placement restriction when both ends are mixed. [Exact line counts and parity equations](METAGRAPH.md) · [Probability bound](RARE.md)

## From the 11–13 line to a physical flip

The same two five-site classes meet by reversing a single diagonal of a shared directed square. The two operations give different board edges. Rotating the three vertices outside the diagonal makes the physical change especially simple: one directed square is replaced by one directed pentagon in the full packing counts, while the shared square survives. Forgetting lengths gives equal numbers of packings at every packing size. Keeping only odd lengths exposes the pentagon and gives two additional Hamiltonian paths. Attaching arbitrary common binary words on the two transitive flanks preserves this polynomial difference exactly. These attachments give 213 unit-crossing midpoints through 8,300 that no transitive exterior realizes. Even with the right flank empty, the 11–13 seed reaches every even midpoint residue modulo arbitrary simultaneous powers of 2, 3 and 11. More generally, modules with the same number of outgoing neighbors of each port in each automorphism orbit have a product rule for the packing difference. A one-square flip always has a black side in every rectangle formed by its two boards and their complements. [Module theorem, common paths and color obstruction](PENTAGON.md)

## Selecting the word

For any fixed exterior and marked arc, four integer sums over paths determine which reflected words give a prescribed signed gain. They also determine the exact linear equation for two independent words. For transitive exteriors whose gains do vary under reflection, at most two effective words meet a specified gain. The neutral central pair \(001,010\) selects exactly \(10,11\) for gain \(+2\), crossing the integer midpoints 340 and 1286. [Arbitrary-exterior selector and perfect-number examples](ARBITRARY.md) · [Transitive formula, even/odd central sites and exact spectra](CENTRAL.md)

For the earlier \(1011,1101\) pair, a single width chosen digit by digit makes the midpoint hit **any even residue modulo any simultaneous powers of \(2,3,11\)** with physical gain two. At the exponent-61 perfect number \(E=2^{60}(2^{61}-1)\), an exact effective word in this family must have length 36–58. All 337,456,552 words in that range with at most seven constant runs miss. The 36-bit choice \(111101111111000000000010000000111111\) gives a 78-site unit crossing whose midpoint exceeds \(E\) by about \(1.65\times10^{-7}E\). Any exact lower witness in this even-order family has height \(3\bmod4\) and therefore occupies a merged pair of distinct converse classes. This family still has unresolved words with more runs. The exact crossing at \(E\) and the unrestricted Chan–Pak conjecture remain open. [Integral congruence selector and finite search](SELECTOR.md)

The inherited [shared-square and subset-sum rule](../pfaffian_pentagon_boundary_20261129/PORTS.md) concerns a physical one-arc reversal. A literal metagraph complement reverses all nonpath arcs; the [earlier paired-black quotient](../merged_metagraph_black_quotient_bridges_20261020/README.md) records its loops and multiplicities. Combining the constructions requires the common Hamiltonian path and marked diagonal as additional data. All statistics above specify which operation they count. [Chan and Pak, Conjecture 6.2](https://www.math.ucla.edu/~pak/papers/DominoPermanent16.pdf)

Reproduction commands for each exhaustive search accompany the corresponding proof. For a quick independent replay of the small structures and the twelve-site witness, run the following in this directory.

~~~sh
python3 -B packing_square.py
python3 -B shell_selector.py
python3 -B triangle_ports.py
python3 -B triangle_lift.py
python3 -B quotient_replay.py --max-n 6
python3 -B draw_quotient.py
~~~
