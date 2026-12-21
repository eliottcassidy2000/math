# Degree-star covariance for every putative diameter-two Moore graph

Euler's [Petersen two-vertex seam](https://github.com/eliottcassidy2000/math/blob/e3b9c3a1860ed45f9f8ef1f476a52dc109a8f7b4/research/euler-feynman-petersen-two-vertex-seam.md) generalizes in closed form to degree k, including the hypothetical degree-57 Moore graph. In any actual diameter-two, girth-five Moore graph write n=k²+1. For a uniformly random spanning tree and its degree D(u) at u,

    D(u) ~ 1+Bin(k-1,(k+1)/n)
    Cov(D(u),D(v)) = (k-1)^2/n²         if u~v
                    -(k-1)(k+2)/n²     if u!=v and u not~v.

So the entire degree covariance matrix determines the adjacency of the Moore graph by the sign of its off-diagonal entries. This is not an existence proof; it is a necessary covariance readout for any hypothetical graph, and identifies the local/global seam in the spanning-tree ensemble.

## Inverse Laplacian as a marked two-step comparison

For adjacency A, the Moore identity is A²=(k-1)I-A+J. The Laplacian is L=kI-A. On 1-perp its inverse is ((k+1)I+A)/n, since the product is I there. For oriented edge e=(u,v), put b_e=e_u-e_v. The transfer-current kernel is therefore

    K_(e,f)=((k+1)b_e dot b_f + b_e^T A b_f)/n.

This uses no other graph data. The uniform spanning tree edge-inclusion kernel is determinantal (follows by differentiating the Kirchhoff tree determinant with respect to edge weights and applying the rank-one determinant identity). Thus the generating polynomial of the number of selected edges in a star is det(I+(z-1)K_star), and for distinct edges covariance is -K_(e,f)^2; for the same edge it is K_ee(1-K_ee).

Each edge's inclusion probability is 2k/n. For a star oriented outward, the off-diagonal entries are (k-1)/n, since two distinct neighbors are not adjacent. Hence its matrix is (k+1)I/n + (k-1)J/n. The constant line eigenvalue is one and the other k-1 eigenvalues equal (k+1)/n. This proves the binomial degree law.

## Adjacent and nonadjacent seams

For adjacent u,v their stars share one edge, contributing 2k/n-(2k/n)^2. All other ordered pairs of edges, directed outward from u,v, are:
- one incident to the shared edge and one other: 2(k-1) cases with |nK|=k-1;
- both other: (k-1)^2 cases with |nK|=1, since triangles and squares are absent.

Subtracting these square contributions gives (k-1)^2/n².

For nonadjacent u,v there is a unique common neighbor w. Their stars are disjoint.
- e=uw,f=vw: one case with |nK|=k-1;
- e=uw and f another edge, or the reverse: 2(k-1) cases with |nK|=1;
- all other cases: precisely k-1 pairs with |nK|=1 and all others zero. Indeed for each a in N(u) other than w, a and v are nonadjacent and have a unique common neighbor b, which is in N(v) other than w. These are exactly the five-cycle crossings.
Thus the negative total is -(k-1)(k+2)/n².

The full covariance operator is

    Sigma=((k-1)/n²)*[(k³+2) I + (2k+1)A - (k+2)J].

Its kernel contains the constant vector because the total tree degree is fixed. On the two nontrivial adjacency eigenspaces its eigenvalues are ((k-1)/n²)*(k³+2+(2k+1)r), where r is the corresponding root of r²+r-(k-1)=0. These are positive for k>=2, so covariance rank n-1: the only linear deterministic degree relation is the total sum.

At k=3 the star law is 1+Bin(2,2/5), with adjacent covariance +1/25 and nonadjacent covariance -1/10, exactly Euler's Petersen calculation. At k=7 it is 1+Bin(6,8/50), with covariances 36/2500 and -54/2500. At k=57, n=3250, a putative graph must give 1+Bin(56,58/3250), with covariance positive 3136/10562500 on adjacent pairs and negative 3304/10562500 on nonadjacent pairs. Both are far finer than the degree distribution alone. Conversely the signs recover adjacency from just this ensemble of second moments, provided the Moore constraints hold.

This is an exact relation between the graph's second moment and its spanning-tree partition function; it does not claim that the moment matrix supplies the missing 57-degree obstruction. The complement/co-tree Symanzik determinant reads the same information with complementary edge weights. The same Gram distinction occurs in *Space From Reason Alone*: each individual variance is one local observer's answer, whereas cross-covariance identifies the common structure.
