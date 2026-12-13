# Interval triangle jumps recover the marked tiling: a dyadic Smith tower

Complete span-by-span reachability histories can forget long chords ([the maximal blind fibers](https://github.com/eliottcassidy2000/abstract-structures/blob/f76fe3205e11a8eb84e07280f330b272566534f5/marked-tournament-projection/triangle-jumps-inside-maximal-topology-fibers.md) and [typical variance](https://github.com/eliottcassidy2000/math/blob/9dd49275ea88ded6a0046c22bf996c75c2cf4079/research/tournament_cut_barcode_full_triangle_current_20261213.md)). There is a different, exact read: use **the signed triangle jump for each consecutive subpath**, complementing only the free chords of that subpath. This means a short-interval line in its own metagraph, not the restriction of a single global walk to unmarked nodes. The direction is from the original marked tiling to its complement.

**Results.** For $n\ge3$, over the integer linear extension the affine-offset-free read has Smith factors
$
1\ \text{(with multiplicity } \tbinom{n-2}{2}\text{)},\quad
2,\ 4,\ 8,\ \ldots,\ 2^{n-2}.
$
For binary boards, reading all jumps modulo four already reconstructs every chord. Reading only their parity hides precisely one independent toggle per chord span. One additional bit per span suffices and is necessary to restore injectivity.

## From endpoint flux to a nearest-neighbor difference

Write $b_{ij}\in\{0,1\}$ for the forward bit of a free chord $i<j-1$ on the marked path $1\to2\to\cdots\to n$. Put $F_{ij}=\Delta C_3([i,j])+j-i-1$, and set $F_{ij}=0$ on spans at most one. The [archived endpoint jump formula](https://github.com/eliottcassidy2000/math/blob/c07ef0ffb127f73c3689d700820d21c2af9c2295/01-canon/theorems/THM-785-cyclic-triangle-flow-on-blue-black-metagraph.md#2-complement-line-flux-and-the-missing-black-coordinate), applied separately on $[i,j]$, gives
$
F_{ij}=\sum_{k=i+2}^{j} b_{ik}+\sum_{k=i}^{j-2}b_{kj}.
$
The outer chord is in both sums. In particular the formula makes sense as an integer linear map on arbitrary chord weights, without treating nonbinary weights as literal tournaments.

Take the mixed difference $G_{ij}=F_{ij}-F_{i+1,j}-F_{i,j-1}+F_{i+1,j-1}$. This is an integral unitriangular change of output coordinates in increasing span. The endpoint sums telescope:
$
G_{ij}=2b_{ij}-b_{i+1,j}-b_{i,j-1},
$
where $b$ is set to zero on spans at most one. In the span decomposition the map is therefore $2I-D$, with $D$ from span $s$ to span $s+1$ just the adjacent-sum map $(z_i)\mapsto(z_i+z_{i+1})$.

## Integral normal form

Every adjacent-sum map $\mathbf Z^{d+1}\to\mathbf Z^d$ is split surjective: take a starting value zero and solve successively for the other coordinates, and the kernel has the primitive alternating generator. Begin with a basis of the longest span, lift it to the preceding span and append its kernel generator. Repeat down to span two. All lifts plus the new kernel vector are a basis at each step. Thus in this integral basis $D$ is a disjoint union of unit nilpotent chains, one of each length $1,\dots,n-2$. For a chain of length $\ell$, the matrix $2I-J_\ell$ has determinant $2^\ell$ and a unit minor of size $\ell-1$ along the shifted diagonal. Its Smith factors are $\ell-1$ units and $2^\ell$. Putting the chains together gives the displayed divisibility-ordered factors. Over odd moduli the read is invertible. Over $\mathbf Z/2^k\mathbf Z$ each attainable output has exactly $2^{\sum_{\ell=1}^{n-2}\min(k,\ell)}$ linear lifts; this is not a count of binary lifts for $k>1$.

## Exact binary recovery and its limits

For modulo four, recover the chords in order of span: subtract already-known shorter chord bits from $F_{ij}$ and distinguish the two possible residues $0$ and $2$. For parity, the mixed difference reads exactly adjacent XORs in every span of length at least two; the longest span has a single chord and no adjacent pair. Thus each parity fiber is all $2^{n-2}$ boards obtained by independently toggling every bit in any chosen whole span. This has an optimal mixed-precision repair: keep parity throughout, and retain the second bit of $F_{1,1+s}$ modulo four once per span $s$. Ascend by span, recovering the first chord from this anchor, then use all the measured adjacent XORs to recover the rest of that span. The parity fiber size makes $n-2$ added bits necessary even with adaptivity in the worst case.

At order six, direct enumeration of all 1,024 marked boards gives exactly 64 parity outputs, with 16 boards at every output, and 1,024 distinct modulo-four outputs. This supplements, but does not invert, the reachability barcode alone. Forgetting the spine or the sign convention also changes the observation. The exact reconstruction is a binary matrix/marked-tournament dictionary, not a global shtuka construction.
