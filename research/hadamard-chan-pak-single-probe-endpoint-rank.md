# One endpoint register needs n−1 public vertices, sharply

For an n-vertex core, n≥3, the [top mod-four register](hadamard-chan-pak-top-mod4-endpoint-register.md) has one coefficient for each endpoint pair. Two or three public vertices span this space by taking XORs of probes. Requiring *one physical probe* to realize any prescribed register instead needs exactly n−1 public vertices. If the public subtournament must be transitive, the answer is n−1 except when n≡5 (mod 6), where it is n.

## Exact single-border image

Let K_ab be the parity of public simple directed paths from a to b of length congruent to n mod 2, including length zero precisely when n is even. Put B=K+K^T, l=K1. The row x_i describes the arcs leaving core vertex i for public vertices. Subtract from the register the all-pairs baseline when n is odd. The resulting alternating matrix D has entries
D_ij = x_i^T B x_j + l^T x_i + l^T x_j.
This follows by counting both directions of the public return, with the last public-to-core leg having incidence vector 1+x_j.

Write R=rank B. If l is in the image of B, translate every x_i by a common solution of Bz=l. This leaves the matrix of pairings under B, and conversely every alternating D of rank at most R has such a representation (put both alternating forms into symplectic normal form).

If l is outside the image of B, choose reference core vertex 0. Center at it: T_ij=D_ij+D_i0+D_0j for i,j≠0. Exactly the matrices with rank T≤R can occur. Indeed, T is the pullback along x_i+x_0. Conversely take x_0=0, choose vectors representing T by symplectic normal form, then adjust each by a multiple of a radical vector on which l is 1 to choose the independent entries D_i0 without modifying T.

## Lower bounds and an attaining border

For n even, arbitrary D includes rank n, while the display factors through the b+1 coordinates (x_i,1) when there are b public vertices. Thus b≥n−1. For n odd the centered T can have rank n−1, and its rank is at most b. This lower bound applies even if the public subtournament is allowed to vary with the desired register.

For even n use a transitive border of b=n−1 vertices. For a<b in this linear order, the relevant even-length paths have odd parity exactly at distance 2: count the subsets of an odd number of the intermediate vertices. Along the diagonal K is 1. Consequently B is the disjoint union of the two parity paths, one of odd order and one of even order. Its rank is b−1=n−2, and l is nonzero on the radical: l indicates just the last vertex of each path, and the kernel vector on the odd-order path alternates 1,0,1,...,1. Every centered T is an alternating matrix of odd order n−1, of rank at most n−2, so every register occurs.

For odd n it suffices to build an invertible B on b=n−1 (even) public vertices. A transitive even border has B the distance-1-and-2 band matrix (odd-length path parity). On two vertices it is invertible. On four vertices an invertible nontransitive option has outgoing masks [8,1,3,6], giving B row masks [4,12,3,2]. On six transitive vertices the inverse has row masks [28,56,57,39,7,14], so in particular its upper-left 2×2 corner vanishes.

Append a transitive six-block with cross arcs all forward. The cross part W of the new B has nonzero entries in at most its first two new columns: a path crossing the seam factors into an old portion and a suffix ending at the chosen new vertex, and each parity class of that suffix has even size as soon as the endpoint has at least two earlier vertices in its new block. The Schur correction W B6^−1 W^T is therefore zero. Thus appending six increases rank by six. The base blocks of orders 0,2,4 prove existence at every even order.

For a wholly transitive border start instead from paths of orders 0–5, whose band matrix ranks are 0,0,2,2,2,4. The same six-block argument yields the full rank table by periodic addition. At b=n−1 even, rank falls short exactly for b≡4 mod 6; then b+1 has rank b and suffices. Regardless of l, when R≥n−1 both the full matrix D and its centered matrix have rank at most R at odd n.

A fixed two-public-vertex strong collar can be inserted after the chosen construction without changing its mod-four bit. The sharp n−1 count refers to arbitrary tournaments as hosts, without imposing this last collar.

This is a single-probe realizability theorem for the *top coefficient register*. It does not solve fixed erasure decoding or determine which exact Hamiltonian path counts occur.
