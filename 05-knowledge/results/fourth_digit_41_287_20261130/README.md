# The fourth binary digit with two permanent backwards arcs

Let \(H(T)\) count ordered Hamilton paths in a tournament. A digit \(e=0,1\) asks for a child of height \(2h-25+2e\). A paired construction also gives a separate tournament of height seven times the parent and seven times the chosen child.

**PROVED with exact witnesses.** Both children exist through the fourth digit. The sevenfold can be attached with the lower board as an induced subtournament at each of the eight new offsets. A construction with fourteen core vertices goes further: it makes **six successive choices** with the same two backwards arcs on both tracks. **OPEN.** Indefinite branching with adaptive response, all prescribed \(p,7p\), and Chan–Pak's conjecture. [Chan–Pak, Conjecture 6.2](https://www.math.ucla.edu/~pak/papers/DominoPermanent16.pdf)

### What happens at 41 and 287

Start from the old labelled ten-vertex board of height 33. Flip \(\{2,8\}\) and add a vertex beating the labels in outgoing mask 484. The result has height 41. For the other child, flip \(\{2,4\},\{3,9\}\) and use mask 500 to get 43. Before either branch one can add a distinguished vertex \(y\) of mask 486 to obtain the 231 parent. Perform the same changes and let \(y\) beat the newly added vertex. The outcomes are \(287=7\cdot41\) and \(301=7\cdot43\). Deleting the same \(y\) at any of the three stages recovers the exact lower board. [All masks, the other six endpoints, and the sharp \(35\to47\) obstruction](SEED.md)

There is also a fork valid at every spacer length \(j\ge1\). It starts at \(33+544\cdot2^j\) and seven times that height. On either child insert one spacer. Keep the two terminal arcs \(z\to0,z\to1\) and \(0\to1\). At the new width the lower intercepts are 41 and 43 and the upper intercepts are 287 and 301. The four branches require, respectively, six, six, four and seven internal flips. The distinction between a bare height and an intercept matters: a positive spacer term is present in this second construction. [Labelled four-way transition](REUSE.md)

### What survives at successive digits

| Construction | Verified range | Constraint that survives |
|---|---|---|
| Original partially filled matrices from height 25 | All \(0\le d=(h-25)/2\le15\) | Each significant digit inserts one vertex. One inherited flip suffices except at \(35\to47\), where two are necessary at every order. [Proof and exact path counts](SEED.md) |
| Fourth-digit offsets at fixed width | For \(41\le a\le55\) odd, \(m=1,7,\ K\ge6\), \(H=m(a+34\cdot2^K)\) | The sixteen boards can share ten core labels and both terminal arcs. Ten is minimal for this synchronized two-mark packet. [Sharp common order and sibling flip distances](CORES.md) |
| Full paired binary tree from two 15-vertex boards | Six levels, with every lower height and its sevenfold at every node | Fourteen core vertices retain both terminal arcs, their mutual comparison and every old spacer comparison. Each digit adds one spacer and at most 17 core flips. The original 25/175 stems reach these roots. [Construction, bridges and obstruction at depth 13](REUSE.md) |
| Prime targets | All sixteen odd residues modulo 32 have certified pairs above the consecutive prefix | The \(51+34\cdot2^K\) family is divisible by 17. Changing the response supplies \(94{,}489{,}280{,}563\) and \(661{,}424{,}963{,}941\) at offset 51. [Four choices of response and prime certificates](SCALES.md) |

The mechanism is the extra number \(R\) measured with a marked terminal. With \(j\) ordered spacers the count is \(b+2^j R\). Appending an unmarked sink inside the core doubles \(R\) and leaves \(b\) fixed. Prepending a source preserves both. These two operations align the responses, core sizes and labels before a digit is taken. For two marked heads one always has \(R\ge2b+4\). The all-one word keeps increasing \(b\), so any *fixed* \(R\) has a finite depth limit regardless of how many other arcs one can flip. In the positive-intercept model a single odd part of \(R\) can only cover intervals \(q<h\le5q/4-2\), \(q=2^jR\). At least four odd parts are needed for all primes. Four chosen scales satisfy the interval condition and have literal fourth-digit witnesses; the unbounded exact intercept construction remains missing. [Derivation and all-depth compactness criterion](SCALES.md)

### Seven, eight, fourteen and fifteen

In the address tree \(7\to14,15\) means \(39\to53,55\). The address 8 instead gives height 41. A seven-vertex spanning-path presentation has fifteen free comparisons; fixing the closing arc leaves fourteen. Those chart dimensions describe possible orientations of one labelled order. Each of the fourteen-vertex cores above carries an additional terminal on the fifteenth site. Counts depend on the marked incidences and the rooted response. [Frame observer and isomorphism fibres](../tournament_frame_switch_modular_tiles_20261130/README.md)

The numbers also have a literal planar interpretation. A unit-edge drawing of the four-cube can have sixteen distinct image points or at most fourteen. In the fourteen-point case the image consists of two translates of the seven-point hexagon with center. Fixing a proper three-coloring of one copy leaves exactly two extensions across the matching to the other. This describes a single binary coloring choice. For the tournament comparison, even permitting changes to either terminal mark, no fixed core through order nine supplies both fourth-digit siblings on either of the original response tracks. Changes inside the core are essential at those orders. [Planar theorem, Moser spindle and exhaustive terminal comparison](COLORS.md) · [de Grey's finite unit-distance construction](https://arxiv.org/abs/1804.02385)

Each proof links to its local replay. The positive constructions use integer arithmetic and standard Python. The complete small-order classifications also use nauty and a C++ compiler.
