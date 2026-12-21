# Matroid pin matching gives 1,781 depth-six ties with a reserve shore

Conditional on Moore-57, the farther endpoint admits **1,781 positive ties at dyadic depth six** with a whole untouched reserve shore. This equals [Gauss's independent 40-shore upper bound](https://github.com/eliottcassidy2000/math/blob/49bd343d2f83ae3c33c0c828552584747e196e02/research/gauss-moore-40-shore-protected-hall-1781-ties.md). Our variant does not protect particular centers by hand and does not need an arbitrary pin basis to match.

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
