# Matroid pin matching gives 1,759 depth-six ties with a reserve shore

Conditional on Moore-57, the farther endpoint admits **1,759 positive ties at dyadic depth six** with a whole untouched reserve shore, by the sixth-moment version below. First we give the 40-shore version with 1,781 ties. This equals [Gauss's independent 40-shore upper bound](https://github.com/eliottcassidy2000/math/blob/49bd343d2f83ae3c33c0c828552584747e196e02/research/gauss-moore-40-shore-protected-hall-1781-ties.md). Our variant does not protect particular centers by hand and does not need an arbitrary pin basis to match.

Use the notation and reconstruction of [the 39-shore proof](https://github.com/eliottcassidy2000/math/blob/b60a6e37fc9e1014f86e1c052f6be4d2984892ea/research/nemenyi-moore-39-shore-spectral-matching-1826-ties.md). Here $T$ has 40 shores, or 2,240 leaves. Write $Z$ for the $+7$ eigenvectors supported on $T$. The [complementary fifth-moment calculation](https://github.com/eliottcassidy2000/math/blob/109b795d22f81a49fbc4a6cda9515a2bccf11cbc/research/nemenyi-moore-five-shore-pentagon-moment-1789-ties.md) gives a choice where $h=\dim Z\le55\cdot40-1463+35=772$. For the 17 untouched shores the polynomial $(7-x)(10x^2+6x-115)^2$ has mean contrast trace $119700055+94802400/502452720$, below $36\cdot15\cdot477^2$, its value at $-8$ times 36. This proves the 35 bound by the same pentagon average.

## Joint choice of a basis and its matching

Let $U$ be the leaves of 16 untouched shores, reserving the last. For $W\subseteq T$ put $Z_W=\{z\in Z:\operatorname{supp}(z)\subseteq W\}$. A basis of coordinate evaluations of $Z$ can be matched to distinct leaves of $U$ if for each $W\subseteq T$,
\[
 |N_U(W)|\ \ge\ \dim Z_W .
\]
Indeed take the coordinate matroid on $T$ and the transversal matroid from the bipartite adjacency to $U$. In the matroid intersection formula, the transversal rank of $X$ is $\min_{W\subseteq X}(|X\setminus W|+|N_U(W)|)$. Minimizing the sum of that rank and the coordinate rank on $T\setminus X$ reduces to $\min_{W\subseteq T}(r(T\setminus W)+|N_U(W)|)$: the coordinate rank can increase by at most $|X\setminus W|$ when extending $T\setminus X$ to $T\setminus W$, with equality in the minimization achieved by taking $X=W$. Finally $r(T\setminus W)=h-\dim Z_W$.

The spectral neighbor bound from the earlier construction now reads
\[
 |N_U(W)|\ge F(w)=\frac{256w}{225/4+(640-225/4)w/2240},\qquad w=|W|.
\]
The projector onto $Z_W$ is bounded above by the ambient $+7$ projector and vanishes off $W$. The ambient projector has diagonal $1729/3250=0.532$ from $(A+8I-J/50)/15$. Thus $\dim Z_W\le\min(h,0.532w)$. For $w\le793$ the ratio $F(w)/w$ is decreasing and $F(793)>772$ supplies much more than $0.532w$. For $w\ge793$, monotonicity gives $F(w)>772\ge h$. This proves the joint matching condition.

Delete all leaves of $T$ except the matched evaluation basis. Reparent each assigned child below its pin. The reserve shore is still untouched, so every cut is available by the same root and center equations as in the 39-shore proof. The weighted mass-63 relations give at most $3249-2240+772=1781$ positive ties at denominator 64.

The new question to ask of a larger bank is not whether **every** possible basis is matchable. It is whether the neighbor count for a set dominates the dimension of eigenmodes supported on that set. The latter remains applicable when ordinary Hall already fails for some candidate banks. This does not attain the 1,730 lower bound.

## Sixth moment and a local projector bound: 1,759 ties

Take 41 pruned shores and 16 untouched (one of the latter reserved). In [Hadamard's sixth-moment replay](https://github.com/eliottcassidy2000/math/blob/94166949ac531ab53478bdcff28367c704c1d27d/research/hadamard-moore-sixth-moment-complement-1764-ties.md), change the untouched-shore count to 16 and use $q(x)=10x^3-14x^2-226x+189$. The same bound gives
\[
\mathbb E[\operatorname{tr}q(M)^2]/q(-8)^2
\le 6012983592372556800/422021481381339840<15 .
\]
Consequently one complement has at most 14 copies of $-8$, giving $h\le 55\cdot41-1463+14=806$.

The key extra margin is to bound the supported projector using the *actual untouched neighbors* of each leaf $v\in T$. All 16 of these neighbors are pairwise nonadjacent by triangle-freeness. Their ambient $+7$ Gram has diagonal $399/750$ and off-diagonal $-1/750$, while their cross column against $v$ is constant $49/750$. Every vector of $Z$ vanishes on these neighbors. The Schur complement therefore bounds the $Z$ projector at $v$ by
\[
\frac{399}{750}-\frac{16\cdot49^2}{750(399-15)}
=\frac{287}{720}<0.4.
\]
This uses only those 16 neighbors; the other untouched coordinates can only lower the projection. In particular $\dim Z_W\le\min(h,0.4w)$.

With the reserve held back, $F(w)=225w/[225/4+(615-225/4)w/2296]$. At $w=1700$ it exceeds 813, so it exceeds $h$ for larger sets, and $F(w)/w\ge F(1700)/1700>0.4$ for smaller sets. Joint rank-and-matching selection again works. The total is at most $3249-2296+806=\mathbf{1759}$ ties at depth six, with the same protected center cuts. This is 29 above 1,730.
