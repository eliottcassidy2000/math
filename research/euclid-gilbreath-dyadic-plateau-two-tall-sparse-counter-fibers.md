# Two tall exteriors at a dyadic Gilbreath plateau: exact sparse counter fibers

For the two-exterior extension of [Heraclitus's counter fiber](https://github.com/eliottcassidy2000/math/blob/cfb97bd5e8489e8c01322f7fe0ae086353685cd2/research/heraclitus-gilbreath-asymmetric-plateau-exact-counter-fibers.md), let the plateau length be N=2^m with arbitrary bits b in its heights h b. Write A and B for the left and right live-bit vectors, in order from the exterior inward, and K,H for their respective Hamming weights. Both exterior values can exceed h. At fixed K=0,1,2 the possible H are exactly

    K=0:  H=0.
    K=1:  H=2^u, 0≤u≤m.
    K=2:  H=2^u+2^v−2^(w+1),
          0≤w≤min(u,v), u+v−w≤m, and not u=v=w.

Each (u,v,w) is the pair of sizes and intersection of two distinct subsets of an m-set. Its ordered multiplicity is m!/[w!(u−w)!(v−w)!(m−u−v+w)!]; sum over u,v,w giving the desired H and divide by two for unordered pairs. For K=1 the multiplicity at 2^u is binom(m,u). The feasible joint support is symmetric under swapping K and H, since reversing the plateau exchanges sides.

Thus for K≤2 and two tall exteriors z,w, the exact apex support needs only these H values, applying |F^K(z)−F^H(w)| with F(x)=|x−h|. It can be generated in O(m³) instead of enumerating 2^N plateaux. In particular, the opposite side cannot give just one live toll unless a given positive K is a power of two. If K is not in the displayed factor-of-two-difference list either, the opposite side has at least three live tolls. This survives any uncertainty about the individual plateau bits; additional screens may shrink the support.

## Proof

Over F2, left live bits are A=Z b where Z is the subset zeta transform on the m-cube. Right live bits are B=Z R b, where R reverses all coordinates of the vector and therefore complements the subset label of a bit. The single-coordinate zeta matrix is [[1,0],[1,1]] and the complement matrix swaps its two coordinates. The zeta transform is involutory; the single-coordinate product Z R Z is [[1,1],[0,1]]. Tensoring gives B=Zᵀ A. A left bit at subset S therefore contributes on every subset of S. One bit gives 2^|S|, and two bits give the symmetric difference of their two subcubes, subtracting twice their intersection. When two one-sided folds propagate inwards the underlying pure plateau determines each live bit until the exteriors meet, so the final |F^K(z)−F^H(w)| is exact.

For example at length 16, K=1 allows H={1,2,4,8,16}, not every count of the right parity. K=2 allows H={1,2,3,4,6,7,8,12,14,15}. In the simple tall case z=w≥16h, the meeting height is h|K−H|. So H gaps here persist as genuine height gaps, not just gaps in a hidden counter.

Scope: arbitrary binary plateaux of dyadic length, not arbitrary lengths, and not a proof of prime adjacency or of the prime-2 wall.

## Consecutive-prime seam

The consecutive primes 30089, 30091, 30097, 30103, 30109, 30113, 30119, 30133 give half-gaps (1,3,3,3,2,3,7), hence the first normalized difference row (2,0,0,1,1,4). The plateau has h=1, K=1, H=2, and apex 1. Better: without reading H exactly, its even parity plus the dyadic sparse fiber gives H in {2,4}; both yield apex 1. Without that fiber, H=0 would also satisfy the parity and yield the false height 3. This is a local actual-prime certificate, not the main leading wall.
