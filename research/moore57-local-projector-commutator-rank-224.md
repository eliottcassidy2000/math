# Two local Moore projectors: commuting edges and rank-224 nonedges

**Conditional on existence of the graph.** Let $G$ be a diameter-two Moore graph of degree $m+1$, $m\ge3$. Work over any field in which $m\ne0$. The projection $P_x$ on vertex functions is zero on the closed star of $x$; on each of its $m+1$ distance-two fibers, subtract the fiber mean. The fibers consist of the $m$ vertices reached by the corresponding unique length-two branch. For distinct roots,
$$
\operatorname{rank}[P_x,P_z]=
\begin{cases}0&x\sim z,\\4m&x\not\sim z.\end{cases}
$$
In particular a Moore-57 graph would give **0 versus 224**, even in characteristics 3 and 5 where the usual centered adjacency eigenvalues collide. Equivalently the 224 nonzero Smith factors of the nonedge commutator over `Z[1/56]` are all units. This is a necessary certificate, not a construction or nonexistence proof.

## Adjacent roots

The outside vertices form the full $m\times m$ edge grid: each vertex has a unique parent at each endpoint, and each allowed parent pair has a unique common neighbor. On the grid the two operators subtract row and column means, which commute. Outside it the first is the centering projector on the opposite endpoint's other neighbors and zero elsewhere, and the second is the centering projector on the first endpoint's other neighbors and zero elsewhere. These supports are disjoint.

## Nonadjacent roots

Write $y$ for the unique common neighbor. Both projectors preserve the $m+1$ vertices of $N(y)$. Remove $y$ itself, where both vanish, from the remaining sector. In that sector the private row sites are $N(z)\setminus\{y\}$, and the private column sites are $N(x)\setminus\{y\}$. A row parent $i\in N(x)\setminus\{y\}$ has exactly one adjacent column parent $j\in N(z)\setminus\{y\}$: $j$ is the common neighbor of $i,z$. This is a bijection by the symmetric argument. After matching indices, each off-diagonal parent pair has one grid site and each diagonal has none. Indeed an adjacent pair has no common neighbor, a nonadjacent pair has exactly one, and for the latter neither root nor any of their neighbors can be the common neighbor. Each row or column fiber is its $m-1$ grid sites plus its private site; the opposite projector kills that private site.

Use matrices $a,b$ of private coordinate columns and $U,V$ of full row and column indicator columns, with $a$ in the rows and $b$ in the columns. Then $U^tV=H=J_m-I_m$. Abbreviate $E_a=aa^t,E_b=bb^t$; on this sector,
$$
P_x=I-E_b-UU^t/m,\qquad P_z=I-E_a-VV^t/m.
$$
Thus the commutator multiplied by $m^2$ is
$$
UHV^t-VHU^t+m(bV^t-Vb^t+Ua^t-aU^t).
$$
In the named column list $W=(U,V,a,b)$, this is $WKW^t$. The coefficient matrix $K$ is an invertible alternating form: its off-diagonal block between $(U,V)$ and $(a,b)$ is $\operatorname{diag}(mI,-mI)$, and its $(a,b)$-square block is zero. The only relation among the named columns is $U\mathbf1-V\mathbf1-a\mathbf1+b\mathbf1=0$: at each occupied cell the row coefficient must be the negative of the column coefficient, and $K_{m,m}$ minus a perfect matching is connected for $m\ge3$. Therefore $W^t$ has image a hyperplane of the $4m$-dimensional symplectic space. The restriction of a nondegenerate alternating form to any hyperplane has precisely a one-dimensional radical, including in characteristic two. The rank on this sector is $4m-2$.

On $N(y)$, write $s=e_x,t=e_z$, and $k=\sum_{w\in N(y)\setminus\{x,z\}} e_w$. The first projector centers on $N(y)\setminus\{x\}$, the second on $N(y)\setminus\{z\}$. Direct multiplication gives
$$
m^2[P_x,P_z]=(s-t)\wedge(k-(m-1)t),\qquad u\wedge v=uv^t-vu^t.
$$
The two columns are independent, so the remaining rank is two. In odd characteristic dividing $m-1$ or $m+1$, this same block has one nilpotent block of size three and the rest zero: the Gram matrix of the two wedge columns is `[[2,m-1],[m-1,m$m-1$]]`, with rank one and determinant $m^2-1$. Consequently the commutator on this sector has square of rank one, cube zero. For $m=56$ this holds at 3, 5, 11 and 19. Thus even the *marked sector* exhibits loss of spectral information without loss of the actual commutator. All field rank assertions give the localized Smith assertion by reduction at each prime not dividing $m$.

## Checks and connections

A direct finite-field replay in the 50-vertex Hoffman–Singleton model verified the Moore identity at all pairs, then checked all 49 pairs from a root: seven commute and 42 have rank 24, independently over fields of orders 5, 7, 11, 13. The explicit model has vertices $(s,x,y)\in\{0,1\}\times\mathbb F_5^2$. Inside a fixed $x$-fiber use $y$-increments ±1 in part 0 and ±2 in part 1. Across parts, $(0,x,y)$ and $(1,z,w)$ are adjacent if $y=xz+w$. For any finite model the projector multiplied by $m$ has entry $m\delta_{ij}-1$ within a common branch, zero elsewhere. Multiply these two integer matrices in both orders, subtract and take field rank. The same replay on the Petersen disjoint-pair model gives 0 versus 6 (not 8): its punctured grid has two components, so there are two named column relations rather than one. The degree-three case is not part of the theorem.

The [archived Moore local Smith split](https://github.com/eliottcassidy2000/math/blob/main/05-knowledge/results/moore57_switching_flags_20261124/LOCAL-SMITH.md) concerns the adjacency or Laplacian in *one* rooted chart. This note keeps the order of applying *two* charts. It uses the [marked-read atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/research/marked-read-frontiers.md) and the [Teichmüller/Hasse failure of first-digit-only tests](https://github.com/eliottcassidy2000/math/blob/27d9a948f3a7d743de45722cd290d4e510444284/research/heraclitus_mobius_teichmuller_short_jet_exact_smith_20261216.md) for a methodological contrast: a collapsed spectrum or truncated shadow can miss an operator that is visible in named addresses. This proof uses no conjecture about Witt packets. A possible next test is a *triple* of these reconstructed charts: pairwise ranks alone say nothing more than which root pairs are adjacent, so an obstruction has to use shared images, the ambient adjacency action, or joint named sectors.
