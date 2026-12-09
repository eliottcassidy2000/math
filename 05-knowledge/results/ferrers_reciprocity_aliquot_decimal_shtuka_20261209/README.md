# A ternary Ferrers gate for quadratic reciprocity

Use a Ferrers box over \(N=\prod_{i=1}^n p_i^2\) for distinct odd primes, routing 0, 1, or 2 copies of each prime to the first side. The two physical products A,B do not directly give a useful Jacobi signal: on a shared prime the original symbol is zero, and after removing the overlap the two products are squares. The correct marked read is to remove the overlap **and take the two square roots**:
\[
 A=gU^2,\qquad B=gV^2,\qquad
 g=\prod_{\text{central}}p_i,\quad
 U=\prod_{\text{left}}p_i,\quad V=\prod_{\text{right}}p_i .
\]
Here \(g,U,V\) are pairwise coprime. A prime at the center is stored in both physical sides and participates in neither residual side. This makes the central slot a genuine neutral insertion, not a claim that its unnormalized Jacobi symbol is 1.

## 1. The three-state gate and its reversible Fibonacci realization

Use local codes \(R=00,\ C=01,\ L=10\), followed by a separator zero, in increasing digit order. The resulting sequence has no adjacent selections and is a marked Zeckendorf word. Reading pairs with the known block lengths and guards is reversible; if words with different lengths can have leading zeros, retain the length (or a terminal mark). Swapping the two sides is a guarded local bit flip, fixing 01. Adding a central prime as the lowest block shifts every old selection by three and changes neither U nor V. Thus the Jacobi signal is identical on every central lift, while the original gcd is not.

The actual Fibonacci transfer is not a scalar doubling. Give the binary digit of index i the vector weight \((F_{i+2},F_{i+1})\), and write \(J=\begin{pmatrix}1&1\\1&0\end{pmatrix}\). The central insertion is \(v\mapsto J^3v+(2,1)\). On the half-integral normalization \(w=2v+(1,1)\) it is exactly \(w\mapsto J^3w\). This is a literal self-similar embedding with a specified which-bit guard.

## 2. Quadratic reciprocity is complementary Ferrers area

For distinct odd primes p,q put \(h(p)=(p-1)/2\). The parity of the lattice count
\[
 A(p,q)=\sum_{i=1}^{h(q)}\left\lfloor\frac{p i}{q}\right\rfloor
\]
is the exponent of \((p/q)\). To see it from Gauss's lemma, reflect each nonzero residue of \(pi\bmod q\) into \(1,\ldots,h(q)\). The reflected values are a permutation of this half interval. A reflected residue changes parity precisely when it is reflected across q. Sum \(pi=q\lfloor pi/q\rfloor+r_i\) modulo two and cancel the two half-interval parity sums. Thus the count has the parity of the number of reflections. In the \(h(p)\)-by-\(h(q)\) lattice rectangle the rational diagonal has no lattice sites, and exchanging the axes partitions the complementary region. Thus
\[
 A(p,q)+A(q,p)=h(p)h(q).
\]
For multiple primes the exact same local swap sign is \((-1)^{h(p)h(q)}\), and the parity of h extends additively under multiplication of odd integers. Consequently swapping two concatenated prime blocks gives the product of their pair swap signs; the order of adjacent swaps in a three-block exchange does not change the result. This is reciprocity as a coherent two-direction readout, not as a new theorem asserting a global absolute cohomology.

## 3. What an entire binary cut deck forgets

Take all primes \(p_i\equiv3\bmod4\). Define \(e_{ij}=[(p_i/p_j)=-1]\) for i≠j. Reciprocity says \(e_{ij}+e_{ji}=1\) over \(\mathbb F_2\), so these are literal tournament comparisons (take \(i\to j\) for bit 1). If all slots are active and x marks the left side (the right side is \(1-x\)), the exponent of \((U/V)\) is
\[
 Q(x)=\sum_i r_i x_i+\sum_{i<j}x_i x_j,\qquad
 r_i=\sum_{j\ne i}e_{ij}.
\]
This follows by expanding \(x^\top E(1-x)\). The quadratic part is universal; the **whole** binary cut deck sees only the vector of outdegree parities. Central slots let the two sides be chosen separately: activating only \(p_i\) on the left and \(p_j\) on the right reads exactly \(e_{ij}\). This is why the third state should be kept even though it contributes no factor to one read.

Fix the Hamilton path on n labels. For n≥4 the free comparison graph (the complement of the path) is connected. Flipping a free arc toggles the parity at its two endpoints. The incidence map over \(\mathbb F_2\) has rank \(n-1\) (use any spanning tree); its kernel is the space of even-edge subgraphs. Thus all binary cut decks have exactly \(2^{(n-1)(n-4)/2}\) fixed-path presentations. Reading the free arcs outside a spanning tree by the two-active-slot test resolves the ambiguity, and that many bits are necessary in the worst case. Choose the spanning trees compatibly as labels are added (attach the new label via the first site); the old readout remains intact and only the new cycle bits need be disclosed.

For five labels this gives exactly **64 presentations → 16 binary-cut decks of size four**, requiring two further bits in the worst case. The separate report to the ten merged tournament nodes comes from isomorphism and converse. Joint enumeration of (node, labelled parity deck) gives **46** reports: 30 singleton, 14 pair, and two triple fibers. This is an exact new comparison of two coarse readers, not an identification of either with the other. At order five the signed binary-cut total is \(+8\) when exactly two row parities are odd and \(-8\) when zero or four are odd. This follows by summing \((-1)^{r\cdot x+\binom{|x|}{2}}\) by the weight of r (the only allowed weights are 0,2,4). Thus five merged nodes, comprising 40 tilings, have 20 positive cuts out of 32; the other five, comprising 24 tilings, have 12. This **20** counts responses of a *different* experiment from the 20 quotient-edge labels in the old clock.

## Links across the earlier tracks

- [Decimal and aliquot primes](DECIMAL_ALIQUOT_PRIMES.md) realizes a chosen prime row, phase, and two cube basins simultaneously, with the shared repetition count visible in the actual aliquot suffix. It also proves an explicit integral-height obstruction at infinite depth.
- [Transfer test](TRANSFER_TEST.md) identifies the shared resultant and the finite Artin object and separates sign compatibility from a global shtuka trace argument.
- [Replay](replay.js) enumerates all 64 boards and 32 cuts per board, verifies a full dyadic phase cycle through depth 15, and certifies the prime with suffix 000045 and its two cube basins.
