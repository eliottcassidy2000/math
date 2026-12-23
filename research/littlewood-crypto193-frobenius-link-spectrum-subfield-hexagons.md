# 193: Exact vertex-link spectrum and the subfield girth seam

Source: [complex.tex](https://github.com/anthropics/crypto-notes/blob/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000193-non-sofic-hyperbolic-group/tex/complex.tex), abstract, introduction and vertex.tex also read. This is an independent finite incidence theorem, not a replacement for the source's non-soficity proof.

Let q=2^m, K=F_q, s>=1, d=2^gcd(m,s). Two shores of a bipartite graph consist of (x,w) and (y,z), with x,y in K and w,z in K^2. Join iff w+z=(x y,x^(2^s)y). Replacing y by its field conjugate is a permutation. For s=1 this is exactly the source's type-12 link whenever its stated subgroup description applies. There are 2 q^3 vertices, q-regular. No 4-cycles: two distinct x values and prescribed w differences in the first coordinate determine y uniquely; equal x values cannot share a neighbor.

## All singular values of the incidence matrix

Fourier transform in the central K^2 coordinates, with additive characters indexed by (a,b). The q-by-q block is H_ab(x,y)=(-1)^Tr((a x+b x^(2^s)) y). Orthogonality gives H_ab H_ab^T(x,x')=q iff L_ab(x)=L_ab(x'), otherwise 0, for L_ab(x)=a x+b x^(2^s). Thus if |ker L|=k the block has q/k singular values sqrt(qk), and q-q/k zeros.

The zero character has k=q. Among nonzero characters, B=(q-1)^2/(d-1) have k=d: both coefficients nonzero, and a/b in the image of x -> x^(2^s-1), of index d-1. All q^2-1-B others have k=1. If d=q, combine the two contributions to the q eigenvalue.

Hence singular values (multiplicities):
* q: 1 from the trivial character;
* sqrt(qd): Bq/d;
* sqrt(q): q(q^2-1-B);
* 0: q-1+B(q-q/d).

This gives the whole real adjacency spectrum by adding both signs (and double the zero multiplicity). It is connected iff d<q, since the q eigenvalue then has multiplicity one. In the source s=1, q=65536, the normalized nontrivial spectral radius is sqrt(2/q), independently of the monomial dimension guard. More generally, for t>=1, 1/(2q^3) Tr A^(2t) = (q^(2t)+B(q/d)(qd)^t+q(q^2-1-B)q^t)/q^3.

For the source's one-central-coordinate links the identical argument gives q (once), sqrt(q) (q(q-1) times), and zero (q-1 times) on the two q^2 shores.

## The hidden subfield is precisely a hexagon

An oriented 6-cycle with a specified starting x-shore vertex uses three pairwise distinct x coordinates. Its three y coordinates satisfy two closure equations with rows (x_i+x_(i+1)) and their 2^s powers. They must be pairwise distinct. After quotienting by the constant y direction the system has a nonzero solution iff the two nonzero x differences have ratio in F_d, i.e. the x triple lies on an affine F_d-line. There are q(q-1)(d-2) such ordered triples. For each, choose y_1 freely, y_2 distinct from it (q-1 choices), and y_3 is unique and different from both. Choose w_1 in q^2 ways; all remaining marks forced. Divide by six (three starting x vertices, two orientations), giving exactly q^4(q-1)^2(d-2)/6 unoriented hexagons. In particular the girth-eight condition is equivalent to gcd(m,s)=1 (including the small disconnected q=2 case).

If d=2, the only non-tree closed walks of length eight are oriented simple 8-cycles. In the q-regular tree the number of length-eight closed walks per vertex is 5q(q-1)^3+5q^2(q-1)^2+3q^3(q-1)+q^4, counting Dyck paths by the number of returns. Subtract this times 2q^3 from Tr A^8, divide by 16. The result simplifies to

C_8 = q^4(q-1)^2((q-2)^2+1)/8.

At q=2,4,8,16 this is 2, 1440, 928256, 363110400. Exact finite field replay of all (a,b) at q=2,4,8,16 and all 1<=s<=m agrees with the kernel histogram, including the degenerate d=q cases.

## Connections

This separates local spectral readout from the global central relation. Related archive roots: [marked subfield conductor](https://github.com/eliottcassidy2000/math/blob/main/research/littlewood-poveda-tournament-stabilizer-all-degree-conductor-a000568.md), [Petersen torsion seam](https://github.com/eliottcassidy2000/math/blob/main/research/m05-petersen-tournament-seam-code-and-seven-point-torsion-repair.md), [cross-prime component forest](https://github.com/eliottcassidy2000/math/blob/345ed48dff4bb19af7fbb283ad417c75bc896694/research/weil-poveda-cross-prime-support-decoder-np-completeness.md). Compare the peer's rank-shell Gauss walk (commit eb0b6fb81f66adffada71550dc4cc7b81bbb3ed3): here the rank shell is the exact linearized-polynomial kernel; it simultaneously sets spectral loss and the first forbidden cycle, a genuinely geometric observable. Does a graph with these same spectral multiplicities necessarily have the same named subfield partitions? Not established.
