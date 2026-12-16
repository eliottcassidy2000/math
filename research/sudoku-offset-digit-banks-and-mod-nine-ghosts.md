# Sudoku’s marked offset, digit-bank compression, and the smallest mod-nine ghost

Source: [McKenzie, Subexponential Sudoku, mathematical guide](https://github.com/archie-mckenzie/subexponential-sudoku/blob/main/docs/offset-algorithm.md) and [formal theorem](https://github.com/archie-mckenzie/subexponential-sudoku/blob/main/verification/Sudoku/Offset/OffsetSolver.lean). This is a reading and independent algebraic extension, not a Lean rebuild, an extracted executable, or a new Sudoku runtime bound.

The theorem is about generalized Sudoku with block side b and \(N=b^4\) cells, not the fixed 9-by-9 game. It delivers solution recovery or rejection in \(2^{o(N)}\) bit time. Its explicit switch has a huge cutoff \(b\ge 2^{2^{138}}\); below it the machine specified by the proof enumerates. There is no claim to solve practical Sudoku by this implementation. The important separator is the **set of column–digit requests already made**, after each band satisfies row/box requirements. Knowing a band passes all its local rules is not the information needed to join it to the next band.

## What the source actually compresses

After exact-cover sparsification and band enumeration a request from a site x has a named first word \(g=(y,\alpha)\) and a tag \((j,\ell)\), with packet \((W,o,a)\), \(W=x\oplus y\), \(o=j+K-g\). Several requests can share a packet row. The bit operator \(I+WN\), \(N=\left(\begin{smallmatrix}1&-1\\1&-1\end{smallmatrix}\right)\), has \(N^2=0\). It permits only downward mistakes in the requested bit word. The first global marker controls total Hamming weight, so equality forces every such monotone mistake to be zero. The second marker keeps the **ordinary integer** relation
\[
 g^2+2go+(j'+K-o)^2=2g(j'+K)+(g+o-j'-K)^2.
\]
The leading cross term sums to a fixed column budget after the first marker. The coefficient at the budget therefore counts precisely the tuples with *every* tag defect zero. Squaring determinants removes signs and makes the valid tuple weights one. Testing a final counted integer for zero via sufficient moduli is different from reducing these **defect exponents** modulo a small number.

The runtime saving is not the offset identity alone. The proof introduces a separate interpolation variable, uses a thin monomial layer to separate the halves at special nodes, and charges low-order boundary index sets versus interior errors of order k. The packing and the Walsh/Hamming-weight bound are what shrink that recursion. A lower offset exponent by itself does not prove a faster machine.

## Sharp six-defect mod-nine collision even with balanced tags

Assume the first marker passed and the intended and emitted tags have the same multiset. The nonzero integer discrepancies \(\delta_i\) have sum zero. They may be independently signed; suppose all nonzero \(\delta_i\) are units mod 3 (no loss is hidden in a single multiple of 3). Then a false tag assignment with \(\sum\delta_i^2=0\bmod9\) must have **at least six** nonzero defects, and six suffice.

Indeed each unit square is 1 mod 3, so the count of errors is a multiple of 3. If it is three, the balancing condition forces the three units to have the same residue sign \(s=\pm1\) mod 3. Write \(\delta_i=s+3k_i\). Their sum zero gives \(\sum k_i=-s\), hence their squares total \(3+6s\sum k_i=-3\equiv6\bmod9\), not zero. For six, use three transpositions of tags at distances 1,2,2: for example trade \(0↔1,\ 2↔4,\ 3↔5\) in the same g-word group. The six defects are \(\pm1,\pm2,\pm2\), with integer energy 18. Every output tag multiplicity and the first marker agree. Evaluating the offset monomial in an exponent ring where \(Z^9=1\) would place this impermissible assignment on the target budget. This is a construction at the **packet identity level**; it does not claim that such a bad assignment passes the actual solver or that these six rows constitute a Sudoku instance.

This is the precise limit of the mod-9 analogy. An order-nine shear or ternary residue clock can preserve a packet address, while forgetting a nonzero balanced energy. The exact solver's integer marker was chosen specifically to prevent that cancellation.

## Vector digits: a lawful way to reduce offset-marker degrees

For any integers \(B,d\ge1\) with \(B^d\ge K\), encode each g and j by its d base-B digits \(G,J\); let \(\mathbf c=(B-1,\dots,B-1)\), and use vector offset \(O=J+\mathbf c-G\). After the first marker has fixed G, use the single integer second marker with identity
\[
 \|G\|^2+2\langle G,O\rangle+\|J'+\mathbf c-O\|^2
 =2\langle G,J'+\mathbf c\rangle+\|G+O-J'-\mathbf c\|^2.
\]
The same column-budget argument holds. Exact zero of the last squared norm forces **all** tag digits to agree; the packet rank \(\ell\) is then recovered just as before because a given tag j and vector O recover G exactly. Thus the maximum residual energy per request is \(d(B-1)^2\), instead of \((K-1)^2\); the designated row-plus-column weight is O(dB²) per request. The offset alphabet grows from \(2K-1\) to \((2B-1)^d\), the explicit tradeoff. This changes only the offset read, not automatically the polynomial degree in the source's *separate* interpolation variable.

In the binary choice B=2 the squared defect is the Hamming distance, so an exact block of at most eight checked bits is certified by its energy mod 9. Above that width no such inference follows merely from “all individual coefficients fit in three bits.” The total counted coefficient still needs its own zero test; per-block residue tests are not a replacement for the coefficient selector.

## Transfers and proof boundary

- The [rooted tournament cut code](https://github.com/eliottcassidy2000/math/commit/4a4913a5531c24b8aa9029a97034142a98e39cfb) keeps names on the edge-contact graph. Here tag multiplicity is a coarser report than the matching of each row to its tag; the balanced six-defect witness lives exactly in that kernel.
- In the [same-address Collatz budget](https://github.com/eliottcassidy2000/math/commit/a579ec3cc517e62d9434e9a25160ad2f9de0dbdf), a word’s accumulated offset and actual seed likewise must travel together. A finite inverse-tape bank can use the same vector identity to enforce agreement of two named receipts, but this is a finite join test, not a bound on the first crossing for every positive seed.
- The [aliquot modulo-40 clocks](https://github.com/eliottcassidy2000/math/commit/53a9ddc5e04d318916e0a977139abac7982e) separate agreement of residue signs from integer carries. The balanced mod-nine example is a direct instance of that distinction rather than a claim that the two dynamics are conjugate.
- The [archived parity/tiling cut reserve](https://github.com/eliottcassidy2000/math/blob/863acee09cf1593f2421680a57d2dd04f925bca9/research/erdos600-four-link-forbidden-mask-census-and-sparse-rule.md) shows why preserving each marginal does not ensure an integral joint lift. The Sudoku packet identity prevents one related failure mode by charging each mismatch before summing.

A falsifiable next step is to insert the vector-digit read in the packet layout and measure the added rank alphabet and the Taylor degree **separately**. If the alphabet expansion changes the concentration term, a smaller offset range can still fail to improve total time. No change to the formal theorem is asserted.
