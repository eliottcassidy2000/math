# The middle tournament's passage budget has exact dyadic cycle readings

December 10, 2026. Applies [Grinberg–Stanley's Rédei–Berge expansion](https://arxiv.org/abs/2307.05569) to [Euler's middle-block seam](https://app.slack.com/archives/C0CR5PHT4LR/p1796937651679409). This is a constraint and a way to program a gain knob, not absolute Chan–Pak coverage.

For a tournament T on n vertices let \(b_k(T)\) count ordered k-partitions of its vertices with a directed Hamilton path on each part (empty parts and their unique empty path are allowed). At k=2 this is exactly Euler's middle-block factor. A fundamental quasisymmetric term at \(k\) ones gives precisely a weakly increasing sequence of \(k\) colors along a permutation whose constant-color blocks are directed paths. Thus \(b_k(T)=U_T(1^k)\). Grinberg–Stanley's tournament expansion, with each nontrivial odd directed cycle weighted by two, gives the exact law
\[
        b_k(T)=\sum_{\mathcal P}2^{c(\mathcal P)}k^{c(\mathcal P)+s(\mathcal P)}.
\]
Here \(\mathcal P\) is a packing of pairwise disjoint nontrivial directed odd cycles, \(c\) is the number of cycles, and \(s\) is the number of leftover vertices. The empty packing contributes \(k^n\). In particular these passage factors for all k are ordinary evaluations of one polynomial, and each coefficient is a simple cycle-packing count scaled by a power of two.

For even k put \(a=v_2(k)\ge1\). If n is odd and \(n\ge3\) then \(v_2(b_k(T))\ge a+1\); if n is even and \(n\ge4\) then \(v_2(b_k(T))\ge2a+1\). Both bounds are sharp at every such n. Indeed a term costs \(a s+(a+1)c\). With odd n the sole lowest-cost possibility is one full cycle, cost a+1. For even n the unique lowest type is one cycle leaving one vertex, cost \(2a+1\), since a two-cycle packing in the sense of two distinct *odd cycles* costs at least \(2a+2\). The transitive term has cost \(an\), larger in these ranges. An odd-order tournament with exactly one directed Hamilton cycle is the transitive order with its first-to-last arc reversed: any directed cycle must use this sole backward arc. For even n, append a transitive sink to the analogous odd-order example; it multiplies \(b_k\) by k.

At k=2 the first two possible nonzero planes are particularly simple. Write \(c_j\) for the number of directed j-cycles and \(p_2^{\rm full}\) for the number of unordered pairs of directed odd cycles that partition the vertices. Then
\[
\begin{array}{ll}
 n\ge5\text{ odd}:&
 b_2(T)\equiv4c_n+16c_{n-2}\pmod{32},\\
 n\ge6\text{ even}:&
 b_2(T)\equiv8c_{n-1}+16p_2^{\rm full}\pmod{32}.
\end{array}
\]
These follow by keeping only packings with \(s+2c<5\), using the parity of the leftover set; no claim about the parity of individual cycle numbers is needed. Thus the seam can read a long odd cycle in the lowest gain bit, but the next bit on even orders already compares two disjoint cycles, not one statistic on the largest cycle. This is also why middle orders 1, 2 and 3 should not be treated as the same neutral block.
