# Exact third-excited simplex shell: two triangle chiralities and a corner spike (194)

Manifest only: 000194-wall-d2-counterexample, tree 16dd1efedd336e9ea3b063800a7e5dc7f72d326a. Independent combinatorics. Extend [193](https://github.com/eliottcassidy2000/math/commit/633cea41060993981baf516a00c203736fb7c507) and the peer rough-factor triangle/hypergraph discussion. At excess three over a complete d-dimensional simplex, the exact incidence count distinguishes two opposite triangular configurations that an ordinary pairwise edge count cannot separate.

Let the old boundary be all positive compositions of L into d parts, N=binom(L-1,d-1), next shell M=binom(L,d-1), with L>d. Full simplex includes all earlier layers. All diagrams with total moment sum exactly three above minimum have one of two forms:
  (a) remove three distinct old-shell cells, insert three distinct next-shell cells, none immediate successors of any removed;
  (b) remove two distinct old-shell cells and add one next-shell cell plus its unique immediate successor in shell L+2.
In (b), the L+2 cell is a corner (precisely one coordinate >1), otherwise it would have at least two missing predecessors. The corresponding next-shell corner and its old-shell predecessor must be retained correctly: the old predecessor is forbidden as either removal. Thus (b) contributes exactly d binom(N-1,2). This classification follows from layer cost counting: a removal below old boundary needs at least d immediate old successors removed as well, already costing >=d+2>=4; a single added cell further outward needs missing intermediate predecessors. No other exchanges of total cost three are valid.

## Triple incidence calculation
The graph on old-shell cells joins u,v iff difference e_i-e_j; adjacent cells share exactly one next-shell successor. Let J be its edges, W its wedges (two incident distinct edges), and T_+,T_- its two triangle types:
 J=d(d-1)/2 * binom(L-2,d-1),
 S1=d binom(L-2,d-1), S2=d(d-1) binom(L-3,d-1),
 W=[(d-1)^2(S1+S2)-(d-1)S1]/2.
Here degree(u)=(d-1) times the number of coordinates of u greater than 1; S1 sums this number, S2 sums its ordered unequal-coordinate pairs. The wedge expression is just sum binom(deg,2).

Every triangle is exactly one of two types. Given two directed transfers from u, adjacency of their two endpoints forces either equal gained coordinate or equal lost coordinate. Equal gained coordinate means the three old cells are three distinct predecessors of the SAME next-shell cell (type +); equal lost means they are three distinct successors of a COMMON preceding-shell cell (type -). They cannot satisfy both (that would repeat a transfer). Hence
 T_+=binom(d,3) binom(L-3,d-1),
 T_-=binom(d,3) binom(L-2,d-1).
This counts each geometric triangle exactly once by its common node and chosen three coordinate directions. For d=2 both vanish.

Let T=T_++T_-. Among unordered triples of old cells, the counts with exactly 0,1,2,3 incidence edges are
 n3=T, n2=W-3T, n1=J(N-2)-2n2-3T,
 n0=binom(N,3)-n1-n2-T.
A three-cell removed set forbids 3d-e+t next-shell cells, where e is its number of pairwise adjacency edges and t=1 exactly for type+ triangle (triple overlap). The exact first term (a) is therefore
   sum_(e=0)^2 n_e binom(M-3d+e,3)
   + T_- binom(M-3d+3,3)
   + T_+ binom(M-3d+2,3).
Add d binom(N-1,2) from (b), and treat binomial coefficients with insufficient nonnegative upper argument as zero. This is a closed formula in d,L. In particular a pairwise adjacency count alone would confuse the two triangular chiralities and overcount the common-successor case by one available cell.

Direct exact enumeration of all old-cell triples and their explicit successor sets confirmed this formula for d=2,3,4 and L=d+1,...,d+5. The extra corner spike arises at exactly the third excitation: it is absent from the first two shells. This is a literal 2→3 geometric transition.

Roots: [Sierpinski trivalent holes](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/sierpinski-holes-cover-parity-and-trivalent-clocks.md), [27/125 affine octahedral ports](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/27-125-affine-lift-and-octahedral-ports.md), [opposite-pair Ferrers diagrams](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/crt-opposite-pair-partitions-force-signed-ferrers-diagrams.md). Peer rough triprime linear hypergraph has genuine 3-vs-3 trades and needs triple incidence beyond pairwise Sidon; this simpler simplex shell gives an exact analogous failure of the pair-only observer. No assertion about occurrence of actual prime gaps.
