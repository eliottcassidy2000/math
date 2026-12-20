# All attainable first-live masks of a fixed-rank quadratic plateau

[The sharp deadline](https://github.com/eliottcassidy2000/math/blob/7d5cf81ea16605c60948a5f205b5eb1a56d4bb20/research/gauss-gilbreath-quadratic-plateau-first-live-rank-budget.md) gives the latest possible first 1 at rank 2k. One can in fact characterize **every** possible index (without imposing balance). Let q be a Boolean quadratic on m bits, with polar rank 2k≥2 and the usual binary order. Then the complete attainable set of first-live indices is:

* 0;
* the masks 2^j for 0≤j≤m−k;
* the masks 2^j+2^i for 0≤i<j≤m−k.

Here k≤floor(m/2), as usual. In particular the exact obstruction is the highest one-bit of the *first monomial*, not a prefix length rounded to a dyadic block. There are no first-live indices of binary weight three or more. The rank-zero case consists of the affine masks 0,2^j when q is nonzero.

Proof: the first live index is the least nonzero algebraic normal form mask. For a singleton leading mask 2^j or pair mask 2^j+2^i, all quadratic edges touch the shore of variables j,…,m−1: an edge entirely below j has smaller mask. Such an alternating matrix has rank at most twice the shore size m−j (delete the shore's rows and columns and the remaining block vanishes). Thus j≤m−k. Conversely for a prescribed pair use that single edge first. There are at least k−1 other indices above j. Pair distinct such vertices with distinct unused vertices (possible since m≥2k). Each new edge has larger mask, and the resulting disjoint matching of k edges has rank 2k. For a prescribed singleton use the linear monomial x_j, and a matching of k edges each touching j or a higher index. No such edge has mask at most 2^j. For leading constant 1 add it to any matching. This construction also recovers the known maximum by selecting j=m−k and i=j−1.

Exhaustively checked the rank-versus-first-pair prediction over all polar edge sets through six bits (116 rank/mask queries, comparing with direct enumeration). This supplies a deterministic constraint after a binary plateau has already been certified and recognized as quadratic. It does not prove that prime plateaus have the assumed rank, degree or balance.
