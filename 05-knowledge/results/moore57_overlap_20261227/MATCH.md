# Shared factors force at least 52 disruptions of any balanced split

**PROVED, conditional on existence.** At any root of a diameter-two degree-57 Moore graph, split each of the 57 branches independently into two classes of size 28. A matching is broken if it preserves neither orientation of the split. There are at least **52 broken matchings**, improving the [previous bound of 39](../../../research/ramanujan_moore57_balanced_mixing_floor_thirty_nine.md). If every branch is affected, the bound is **56**. There is no restriction on vertex automorphisms or the alignment of the splits.

A second conclusion applies to **arbitrary** nonempty noncomplete regular simple graphs marked on the 56 slots of each branch, all with the same valency. If every branch touches a matching failing to transport its mark, at least **43** matchings fail. This is an all-affected conclusion. The [prior general bound](../moore57_eleven_20261227/ROBUST.md) concerns arbitrary deletions.

## Two leaves of the failure graph

Use $P_{ij}$ for the permutation transporting branch $j$ to branch $i$. Set $P_{ii}=0$ and $A=(P_{ij})$. For distinct branches, direct and two-step routes hit each target exactly once from every source, by uniqueness of the Moore path. Thus $A^2+A=56I$ on the direct sum of the branch sum-zero spaces. Write $T$ for the block diagonal matrix of adjacency marks, and
$$
 C=AT-TA,\qquad AC+CA=-C.
$$
The last equation holds on all slots since $C$ kills the branch constants. A block $C_{ij}$ is nonzero precisely when the matching $ij$ fails. For balanced halves we may equivalently take $T_i=x_i x_i^*/56$ with $x_i$ the sign vector of the split. This scales all commutator blocks by a common factor compared with marking the union of the two cliques.

Let $F$ be the graph of failed matchings, with $m$ edges. An isolated edge $ij$ is impossible. At $(i,j)$ both products in $AC+CA$ would vanish, since $A$ has zero diagonal blocks.

Suppose every branch is affected. Call the degree-one vertices of $F$ leaves and their neighbors centers. These are vertices of $F$, distinct from the 56 slots within a branch. Write $L$ for the number of leaves and $h$ for the number of centers. By the isolated-edge exclusion each center has degree at least two. Degree sums give
$$
 L\ge114-2m,\qquad h\ge57-m.
$$
For the second bound the centers have at least $L$ incidences, with at least two at each of the remaining $57-L-h$ vertices outside the leaves and centers.

Suppose a center $j$ has two leaves $p,q$. The $(p,q)$ block of the commutator equation gives
$$
 D_j=T_j-P_{jp}T_p P_{pj}=T_j-P_{jq}T_q P_{qj}.
$$
So $C_{pj}=P_{pj}D_j$ and $C_{jp}=-D_jP_{jp}$, and likewise for $q$. For any other center $k$ and one of its leaves $i$, the $(i,p)$ and $(i,q)$ blocks give
$$
 P_{ij}D_jP_{jp}=P_{ik}D_kP_{kp},\qquad
 P_{ij}D_jP_{jq}=P_{ik}D_kP_{kq},
$$
where $D_k=T_k-P_{ki}T_i P_{ik}$. Multiply respectively on the right by $P_{pk},P_{qk}$, cancel the common factors and transpose. This gives
$$
 P_{kp}P_{pj}D_j=P_{kq}P_{qj}D_j.
$$
The same identity holds for $k=j$. Hence the $h$ routes $p\to k\to q$ all take $P_{pj}D_j$ to the same matrix $P_{qj}D_j$. The routes send each slot to distinct destinations, so **each row type of $D_j$ occurs at least $h$ times**.

Any nonzero symmetric matrix with zero diagonal and zero row sums has at least four row types. Indeed, by symmetry the type classes give constant blocks, with zero diagonal blocks. Summing entries of each block gives a symmetric zero-diagonal matrix with zero row sums, which must vanish if there are at most three classes. Consequently $h\le14$ if any center has two leaves. When $m\le42$, at least 30 leaves force such a center, but $h\ge15$. This proves the general all-affected assertion.

## Balanced halves when every branch is affected

Suppose $m\le55$, so $h\ge2$. Let $b$ count the incidences from centers to nonleaves. The same degree count gives
$$
 b\le 2(m-57+h)\le2h-4.
$$
Choose a center $j$ with at most one nonleaf neighbor, and a second center $k$ not adjacent to $j$ in $F$. This is possible even for $h=2$ since then $b=0$. Take leaves $p,i$ at $j,k$ respectively.

At each center $j$ write $y_j=P_{jp}x_p$ using any of its leaves $p$. Then
$$
 D_j=T_j-P_{jp}T_pP_{pj}=(x_jx_j^*-y_jy_j^*)/56
$$
is independent of the leaf by the earlier two-leaf equation. Its image is the plane spanned by $x_j,y_j$, since the two vectors are not proportional. Its only sign vectors are $\pm x_j,\pm y_j$. Indeed both agreement and disagreement occur, forcing the two coefficients $u,v$ of any sign vector to satisfy $|u+v|=|u-v|=1$.

For our chosen $j$, write $K=N_F(j)$. In fact
$$
 C_{qj}=P_{qj}D_j\qquad(q\in K).
$$
This holds for all leaves. If there is a single additional neighbor $q$, put $D'=T_j-P_{jq}T_qP_{qj}$. The $(p,j)$ equation is
$$
 \left(P_{pj}+\sum_{w\in K\setminus\{p,q\}} P_{pw}P_{wj}\right) D_j
 +P_{pq}P_{qj}D'=0.
$$
Thus $\ker D_j\subseteq\ker D'$, since the coefficient of $D'$ is invertible. Both differences are symmetric of rank two, so their images coincide. Since $P_{jq}x_q$ is a sign vector in this plane and the matching is broken, it must be $\pm y_j$. This proves $D'=D_j$.

Now the $(p,j)$ equation, whether there was an additional neighbor or not, is
$$
 \left(P_{pj}+\sum_{w\in K\setminus\{p\}} P_{pw}P_{wj}\right) D_j=0.
$$
The image of $D_j$ contains $x_j$, so $|K|$ sign vectors sum to zero. In particular $|K|$ is even.

The $(i,j)$ equation at the external leaf is
$$
 \left(\sum_{w\in K} P_{iw}P_{wj}\right) D_j + P_{ik}D_k P_{kj}=0.
$$
Again kernel inclusion and equal rank show that $P_{kj}$ takes the image plane of $D_j$ to that of $D_k$. The edge $kj$ is unbroken, so $P_{kj}x_j=\pm x_k$. By the four sign vectors in the plane this forces $P_{kj}y_j=\pm y_k$ too. Consequently $D_kP_{kj}=P_{kj}D_j$, and the equation now makes $|K|+1$ sign vectors sum to zero upon applying the coefficient of $D_j$ to $x_j$. This contradicts the even degree just obtained.

## Balanced halves with a clean branch

Let $t$ count affected branches and $c=57-t>0$. Zero failures are excluded by [full holonomy](../moore57_eleven_20261227/HOLONOMY.md). Suppose $m\le51$. For an affected branch $j$ with broken neighbors $K$, the $(i,j)$ equation at each clean $i$ gives
$$
 \sum_{k\in K} P_{ik}C_{kj}=0.
$$
Thus degree one is impossible. At degree two the $c$ routes between the two neighbors via clean branches all carry the first commutator block to the negative of the second. The same four-row-type bound as before gives $c\le14$, so $t\ge43$. This conflicts with the [clean-branch density bound](../../../research/moore57-cubic-anchors-cannot-host-low-pairs-clean-floor-thirty-six.md) $5m\ge6t$. Here is the argument for that bound.

Orient all signs by transport from one clean anchor. At each affected branch the sum of incoming words from broken neighbors is a multiple of the local sign word, by the sharp route sum from the anchor. At a degree-two vertex the two incoming words must therefore be opposite. Two adjacent degree-two vertices with different other neighbors would have three possibly nonclean routes between them, with correlations equal up to sign by this opposition, and the other 53 routes have signs $\pm1$. Their sum cannot vanish since each of the three correlations is a multiple of $1/14$ strictly between $-1$ and 1, excluding $\pm1/3$. With the same other neighbor, that neighbor cannot also have degree two since the route through it then preserves the split and only the direct route fails.

For such an adjacent pair let $a$ be the direct correlation, with inner products normalized by 56. The two words they transport to their common higher neighbor both have correlation $-a$ with its word, by opposition. Their mutual correlation is also $-a$, because its sum with $a$ must cancel a sum of 54 signs and has absolute value less than two. If the higher neighbor were cubic its three incoming broken words would sum to $\eta$ times its sign word, $\eta=\pm1$. Their disagreements with that signed target partition the slots. Thus the two words have mutual correlation $-1-2\eta a$. Equating this to $-a$ forces $a=-1$ or $1/3$, both impossible.

If there are $u$ degree-two vertices, the $2m-2u$ incidences at higher vertices must cover at least one neighbor of each. At least $4u-2m$ degree-two vertices therefore occur in adjacent pairs, each using a separate incidence at a vertex of degree at least four. The number of such incidences is at most $4(2m-3t+u)$ by summing $d\le4(d-3)$ over degrees $d\ge4$. Thus $5m\ge6t$, as claimed.

Compress $A$ to the 57 unit sign lines, clean branches first, obtaining
$$
 B=\begin{pmatrix}H&X\\ X^*&Y\end{pmatrix}.
$$
Here $H$ has zero diagonal and signs off diagonal, and $X$ has sign entries. Since every clean column maps entirely into the chosen lines, $B^2+B=56I$ on those columns. In particular $HX+XY+X=0$ and $H^2+H+XX^*=56I$. Put $r=\operatorname{rank}X$. On $\ker X^*$, $H$ has eigenvalues $7,-8$, with multiplicity $j\le1$ of $-8$ since modulo two $H$ equals $J+I$, of nullity at most one. This follows by comparing ranks of $H+8I$ over the rationals and modulo two.

The restrictions of $H$ to $\operatorname{im}X$ and of $-I-Y$ to $\operatorname{im}X^*$ are similar via $X$. Since both diagonal blocks have trace zero, the trace of $Y$ on $\operatorname{im}X^*$ equals $7(c-r)-15j-r$. On the remaining $t-r$ dimensions the eigenvalues of $Y$ are at least $-8$ by compression. Consequently
$$
 7c-15j\le8t,
$$
so $t\ge26$. There must be a cubic vertex since $4t>102$ and the minimum affected degree is now three.

## A cubic vertex requires at least 39 affected branches

At a cubic vertex $j$, orient all signs from the clean anchor as before. The three incoming broken words $y_k=P_{jk}x_k$ for $k\in K=N_F(j)$ sum to $\pm x_j$. Reverse $x_j$ if needed so the sum is $x_j$. Each word disagrees with it on one of three nonempty sets $S_k$ partitioning the slots. For any clean branch $i$ write $P_{ik}x_k=\epsilon_{ik}x_i$. The sharp route identity from $i$ to $j$ makes $\sum_{k\in K}\epsilon_{ik}y_k$ a multiple of $x_j$. Comparing the three parts forces all three signs equal, say $\epsilon_i$.

The commutator equation $\sum_{k\in K}P_{ik}C_{kj}=0$ now gives
$$
 \sum_{k\in K} P_{ik}P_{kj}x_j=\epsilon_i x_i.
$$
Indeed after multiplying by 56 the three positive terms have common right factor $x_j^*$ and the negative terms sum to $-\epsilon_i x_i\sum_k y_k^*=-\epsilon_i x_i x_j^*$. Consequently the images $P_{ik}P_{kj}S_k$ again partition the slots of $i$. These are exactly the disagreement sets of the three summands with their signed target.

Each $D_k'=P_{kj}S_k$ contains equal numbers $n_k>0$ of positive and negative slots of $x_k$ by balance, and $\sum_k n_k=28$. Fix $l\in K$ and choose a positive slot of $x_k$ in $D_k'$ for any other $k\in K$. All $c$ routes from $k$ to $l$ via a clean $i$ take this slot to a positive slot of $x_l$ because the signs through $i$ agree. Moreover none lands in $D_l'$, by disjointness of the two transported disagreement sets at $i$. Sharpness makes the destinations distinct. Therefore
$$
 c\le28-n_l\qquad(l\in K).
$$
Summing gives $3c\le56$, so $c\le18$ and $t\ge39$. The minimum degree three then demands at least 59 failures, the final contradiction.

The argument uses the same factors of the sharp route lists for every branch pair. It supplies necessary conditions, with no claim of attainability or of nonexistence of the graph.
