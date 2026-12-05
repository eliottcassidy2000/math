# Sparse carriers, paired tilings, and the exact five-state interface

This recovers the [original trijection](../trijection_four_nodes_three_edges_20261020.md), the [Euler-characteristic carrier criterion](../marked_carriers_euler_characteristic_tiers_20261027.md), the [matrix/tiling dictionary](../digraph721_20261109/README.md), the [one-fixed/two-split refinement](../perpendicular_refinement_20261116/README.md), and the [three-node four-vertex atom](../chanpak_single_arc_offset_fork_20261205/README.md).

## 1. Three tournament types versus three carrier choices

At order four the ordinary undirected four-vertex, three-edge graphs are only \(P_4,K_3\sqcup K_1,K_{1,3}\). Mark them respectively as a directed Hamiltonian path, a directed triangle plus the unused vertex, or a coherent in- or out-star. Here are the multiplicities **inside one representative tournament** in each converse-merged node:

| merged tournament node | directed paths \(P_4\) | cyclic-triangle carrier \(K_3\sqcup K_1\) | source/sink star |
|---|---:|---:|---:|
| \(T\), transitive | 1 | 0 | 2 |
| \(M\), triangle plus source/sink | 3 | 1 | 1 |
| \(S\), strong | 5 | 2 | 0 |

These two trios are not in bijection by support. The path is present in all three; the middle admits all three, and each extreme admits two. The triangle and star multiplicities sum to 2 throughout, and the path count is \(1+2c_3\). There are eight path *tilings*, rather than \(1+3+5=9\): each middle representative has a three-element automorphism group, and there are two middle classes before taking converse. Marked path types are \(H/|\operatorname{Aut}|\) per class. The total marked line/cycle/star counts are \(8,4,4\) as in the original trijection.

For a simple carrier \(G\) with \(n\) vertices and exactly \(n-1\) edges, fixing orientations of the marked edges leaves \(\binom{n-1}{2}\) independent pair slots. This statement does not require \(G\) to be connected. With \(c\) components the cycle-space dimension is \(c-1\). A useful concrete chart is to choose a spanning forest, add \(c-1\) virtual bridges to make a tree, and pair those bridges with the \(c-1\) original off-forest edges. Transfer into those paired slots, keeping the choices as part of the marking. The [older equivariance audit](../chanpak_trijection_one_chord_20261128/README.md) is why the marking cannot simply be erased. With a path carrier the edge ordering already supplies the chart.

## 2. The matrix is a tagged pair of tilings

For a binary \(d\times d\) matrix \(A\), take positions \(0,\ldots,d\) on a marked path and read a chord \((i,j)\), \(j\ge i+2\), by
\[
 u_{ij}=A_{i,j-1},\qquad v_{ij}=A_{j-1,i},\qquad w_i=A_{ii}.
\]
Thus
\[
 \{0,1\}^{d\times d}\ \cong\ \mathcal T_{d+1}\times\mathcal T_{d+1}\times\{0,1\}^d ,
\]
where \(\mathcal T_{d+1}\) is the set of framed tilings on \(d+1\) vertices, not its class quotient. The two perspectives are the two triangular halves. The diagonal ties the same \(d\) adjacent path sites together. It can be read as orientations on those marked edges, but with arbitrary orientations that marked path need not be a directed Hamiltonian path. The tiling codec separately fixes the reference path forward in both perspectives, while keeping the diagonal as extra data. A \(d\)-vertex adjacency tournament satisfies \(w=0\), \(v=\bar u\); the two \((d+1)\)-vertex tilings are its *encodings*, not the original \(d\)-vertex graph. Allowing \((u_{ij},v_{ij})=00\) or 11 admits missing or reciprocal arcs, and nonzero \(w\) admits loops in the adjacency interpretation.

There is another exact reading using an arbitrary marked \((d+1,d)\) carrier with an ordered nonedge chart: allow exactly one arc on each marked pair, both independent bits on every unmarked pair, and no loops. The \(d\) marked-direction bits and the two \(\binom d2\)-bit unmarked tables are exactly the tagged square data. If the marked directions were already fixed, the two tables alone remain. This is not the same as demanding the marked path be Hamiltonian in the larger digraph.

Set \(t=|\mathcal T_{d+1}|=2^{\binom d2}\). For every fixed diagonal, \((u,v)\) is the location of a single 1 in a \(t\times t\) address matrix. For varying diagonals there are \(2^d\) such layers. In particular the 512 binary \(3\times3\) matrices are eight diagonal layers of 64 cells on the \(8\times8\) four-vertex tiling address board. At \(d=8\) the two tilings are on nine vertices and the address board is \(2^{28}\) on a side; the sparse coordinate address retains the same 56 bits plus 8 diagonal tags. This is an exact encoding, not bit compression.

There are two distinct algebras. The matrix-unit composition
\[
 E_{uv}E_{xy}=[v=x]E_{uy}
\]
tests whether the outgoing perspective agrees literally with the receiving perspective. One may carry a diagonal tag separately or choose to compose tags by XOR. Entrywise XOR of the original matrices is instead the operation taking \((u,v,w),(x,y,z)\) to \((u\oplus x,v\oplus y,w\oplus z)\). Neither of these operations is ordinary multiplication of the original binary matrices. For example, in order three let \(A\) have only the original entry \(A_{01}=1\), and let \(B\) have only \(B_{12}=1\). Then \(AB\) has only \((0,2)=1\); the product of their one-hot addresses vanishes because the lower triangular table of \(A\) is zero and the upper one of \(B\) is not.

## 3. The minimal exact completion of the three-node atom is five states

Let \(c(u)\) be the converse-merged class of a tiling and \(F(u)=\bar u\) be the line flip. To predict every iteration of \(F\), the least refinement of the observed label \(c(u)\) is
\[
 \rho(u)=(c(u),c(Fu)).
\]
Necessity: if two raw states give different second labels, the very next observation distinguishes them. Sufficiency: \(F^2=1\), so \(F\) acts on these ordered states by swapping their entries. This is the deterministic form of [the block-lumping criterion](https://math.pku.edu.cn/teachers/yaoy/Fall2011/Kemeny-Snell_Chapter6.3-4.pdf#page=2).

For the four-vertex atom the actual fibers of \(\rho\), in chord order \(02,13,03\), are
\[
\begin{array}{c|l}
 TS&000\\
 ST&111\\
 MS&010,100\\
 SM&011,101\\
 SS&001,110 .
\end{array}
\]
From the **three undirected support types** \(T-S,M-S,S-S\), the refinement is literally **one fixed, two split**, \(1\to1,\ 2\to4\): the loop stays one observed state, and the two bridges acquire direction. From the **three tournament nodes**, it is equally accurate to describe the operation as keeping \(T,M\) and splitting \(S\) by its destination, i.e. one class triples. The different descriptions refer to different quotients. The last step from five to eight retains the endpoint tiling inside each fiber; the loop is fixed only on the five-state observer, not on the eight directed tiling addresses.

A consequence is a small exact warning about multiplying after compression. Aggregate the complement permutation matrix to the three nodes in order \(T,M,S\), summing all literal tiling ports. The count matrix is
\[
 Q=\begin{pmatrix}0&0&1\\0&0&2\\1&2&2\end{pmatrix}.
\]
Then \((Q^2)_{TM}=2\), purporting to route transitive to middle in two line flips. The real two-step permutation is the identity, so the true count is zero. The fictitious routes splice the strong blue port to a different strong black port. They cannot concatenate as matrix units. If one row-normalizes \(Q\), the resulting Markov chain has eigenvalues \(1,0,-3/5\); its alternating decay is created by resampling a representative in the merged node at every step. It is not the actual complement dynamics, which has period two. This supplies an exact \(3/5\) in the old matrix/tiling theme without identifying it with any matrix multiplication exponent.

## 4. More edits require more state

For any action of a group \(G\) on framed tilings, the coarsest state that predicts all future class labels under \(G\) records the function \(g\mapsto c(g u)\). Equality of these functions is invariant under the actions and any predictive state must distinguish unequal functions. At order four the group generated by complement and the long chord \(03\) gives six states, splitting the \(SS\) pair, while complement and either short chord already give all eight. The table is obtained by comparing the class labels over the four elements of each generated subgroup.

At **every** order, if all individual free chord flips are permitted, no proper deterministic quotient of framed tilings can preserve all future merged class labels. Given different bitstrings \(u,v\), flip exactly the chord set \(u\). It sends \(u\) to the unique transitive tiling \(0\), but sends \(v\) to \(u\oplus v\ne0\). This separates them. Thus one can compress a restricted family of moves, as in the five-state complement interface, but not retain unrestricted arc-switch composition from class labels alone. For Chan–Pak style searches this points toward finding a small generating family with a provably adequate port state, not assuming the full metagraph quotient can be used as a lossless switch algebra.


## 5. The larger matrix family is useful, but balancing it does not preserve a prescribed total

The [semicomplete census and all-order SCC classification](../session234_digraphs_20261109/PROOFS.md) already show that these bounds are not merely loop effects: a semicomplete digraph with \(H=7\) has exactly two reciprocal pairs, and one with \(H=21\) has one, two, or three. Both values occur with diagonal zero. In the tiling-square address this is failure of \(v=\bar u\) in an exact number of corresponding slots.

There is an exact simultaneous balance identity. Fix all ordinary directed pairs except a marked set \(B\). For each marked pair choose either missing \(00\) or reciprocal \(11\), independently and uniformly. Alternatively choose one of the two tournament orientations \(01,10\), independently and uniformly. The expected Hamiltonian path counts are equal. Each individual path uses at most one direction of any marked pair, and in either experiment each requested direction has probability \(1/2\). The first experiment includes supra-tournament matrices, the second uses only tournaments; equivalently the sums over their \(2^{|B|}\) addresses agree. For one marked pair it reads \(H_{00}+H_{11}=H_{01}+H_{10}\), the [earlier one-defect identity](../egcp_20261109/audit2/a2_thm5041.out). This is a tool for exact sums over address boxes, not a count-preserving projection for a single address. In particular neither \(H=7\) nor \(H=21\) can be transported just by choosing an orientation at each reciprocal pair.
