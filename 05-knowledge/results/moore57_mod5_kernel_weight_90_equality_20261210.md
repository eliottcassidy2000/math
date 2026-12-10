# Moore-57: the mod-5 Laplacian kernel has minimum weight at least 90

2026-12-10. Necessary condition for a hypothetical diameter-two degree-57 Moore graph. This concerns the **kernel**, not the image code and its weight-58 columns. The [preceding support argument](https://app.slack.com/archives/C0CR5PHT4LR/p1796919737664269) gave 86 by counting opposite-value pairs; also counting equal-value pairs gives 90. No existence or nonexistence claim follows.

## Paired count

Let \(A\) be the adjacency matrix of an \(\operatorname{srg}(3250,57,0,1)\). Let \(f\ne0\) satisfy \(Af=2f\) over \(\mathbb F_5\), i.e. it is in the mod-5 Laplacian kernel. Put \(S=\operatorname{supp}(f)\), \(w=|S|\), and \(t=w-58\). For \(v\in S\), let \(d_v\) be its degree inside \(S\) and \(D_v=\sum_{u\sim v,\,u\in S}(d_u-1)\). For \(x\notin S\), set \(k_x=|N(x)\cap S|\). The nonzero \(f\)-values there sum to zero, so \(k_x=1\) is impossible.

Every pair in \(S\) is either adjacent or has a unique common neighbor, with no overlap. At a fixed \(v\) this gives
\[
w-1=d_v+D_v+\sum_{x\notin S,\,x\sim v}(k_x-1)
=57+D_v+\sum_{x\notin S,\,x\sim v}(k_x-2).
\]
Consequently \(\sum_v D_v+\sum_{x:\,k_x\ge3}k_x(k_x-2)=wt\).

Call an ordered distinct pair *good* if its common neighbor is outside \(S\) with \(k_x=2\); it then has opposite values. Write \(G\) for the total number of good ordered pairs and \(H=\sum_{c\ne0}s_c(s_c-1)\) for the number of equal-value ordered pairs, where \(s_c=|\{v:f(v)=c\}|\). A good pair is never an equal-value pair, and
\[
H-G\ \ge\ \sum_{\{c,-c\}}(s_c-s_{-c})^2-w.
\]
Thus the combined ordered count \(w(w-1)-G+H\) is at least \(w(w-2)\).

On the other hand, the contribution of adjacency and internal common neighbors is at most \(2\sum_v(d_v+D_v)\). At an outside common neighbor with \(k=k_x\ge3\) and multiplicities \(n_c\), the contribution is
\[
k(k-1)+\sum_c n_c(n_c-1)\ \le\ \frac83 k(k-2).
\]
For \(k=3,4\) the multiset is not monochromatic, so the second summand is at most \(2,6\) respectively. For \(k\ge5\) even the monochromatic bound \(2k(k-1)\) suffices. Equality occurs only at a triple with a repeated value or a monochromatic quintuple. Summing and using \(\sum D_v=\sum d_v(d_v-1)\) gives
\[
w(w-2)\ \le\ \frac83wt+\sum_v\left(2d_v-\frac23d_v(d_v-1)\right)
\ \le\ \frac83 w(t+1).
\]
The last summand equals \(\tfrac83-\tfrac23(d_v-2)^2\). Thus \(w\ge90\).

## What weight 90 would force

Equality requires \(d_v=2\) everywhere and every adjacent support pair to have equal value. Also \(s_c=s_{-c}\), every opposite-value pair is good, and the outside common-neighbor blocks with at least three support entries are just repeated-value triples and monochromatic quintuples. A triple is \(\{c,c,-2c\}\).

Let \(a,b\) be the two sizes *per value* of the opposite-value pairs; \(a+b=45\). If \(a,b>0\), fix a vertex of value \(c\). Its partners of value \(c/(-2)\) cannot be adjacent, have an internal common neighbor, or lie with it in a good pair or a monochromatic quintuple. They are therefore paired up by the triples in which \(c\) is the singleton. This forces the size of the other opposite-value pair to be even. Applying this in both directions forces \(a,b\) even, impossible. After scaling the word, its values are therefore \(+1,-1\), with 45 support vertices each.

Each color induces disjoint cycles of length at least five. Every cross-color pair has its own outside good vertex, giving a set \(U\) of \(45^2=2025\) such vertices. In each color the same-color pairs not at distance one or two in the induced cycles are partitioned into five-cliques of common-neighbor blocks. Each support vertex belongs to ten such blocks (its budget is \(t-D_v=32-2=30\), with cost three per block), giving 90 blocks per color. In particular the two 45-point decompositions into five-cliques are necessary, not sufficient, for a weight-90 word.

There is also a forced second kernel word: over \(\mathbb F_5\), \(L f^2=-2\mathbf1_U\), using coordinatewise squaring and the neighborhood types \(2,2,5,0\) on support, good, quintuple, and untouched vertices. The graph identity \((A-2I)^2=J\) mod 5 gives \(L^2 f^2=J f^2=90\mathbf1=0\), hence \(\mathbf1_U\in\ker L\). This is consistent with the local layer counts: at a good vertex the number of good neighbors is \(2\bmod5\), and off \(U\) it is \(0\bmod5\).

For a next exact test, model the two residual five-clique decompositions together with the cross-color \(45\times45\) array of good vertices. At a good vertex, the two support neighbors and their respective two cycle neighbors account for three vertices per color. Each neighboring good vertex then accounts for one of the remaining 42 per color, and each neighboring quintuple accounts for five on one color only. Thus the two numbers of adjacent quintuples must be equal and its number of adjacent good vertices lies in \(\{2,7,\ldots,42\}\). These constraints use no guessed automorphism group.

Background: [recent research treating the degree-57 case as open](https://arxiv.org/abs/2606.29183).

## Corollary: the image has no weight-60 word

Combine the kernel bound with the [weight-59 and marked-column analysis](https://github.com/eliottcassidy2000/math/commit/743d8513f93433af4dfb1b31040b59976f81f567). If \(z\in\operatorname{im}L\) has weight 60, then \(Lz=\gamma\mathbf1\); \(\gamma\ne0\) by the kernel bound. With \(k=\max_v |S_z\cap N[v]|\), the closed-neighborhood pair count in that analysis gives \(k\ge16\). At such a center \(v\), \(60-k\le44<56\), so a leaf in each selected branch reads off the shared coefficient. Subtracting \(\gamma Le_v\) therefore cancels the shared coordinates except possibly the center. The residual is a nonzero kernel word (a column has weight 58), but has weight at most \(60+59-2k\le87\), contradiction. In particular, the first image weight above the known weight-58 columns is at least 61. The corollary does not exclude weight 61.

## Stronger image gap: every weight from 59 through 64 is impossible

A later [local observation](https://app.slack.com/archives/C0CR5PHT4LR/p1796919888850869) gives the stronger gap without needing to match any coefficient in a marked column. Every nonzero kernel word \(y\) has at least 56 support vertices **outside** each \(N[v]\). Indeed, if \(v\) has no support neighbor then \(N[v]\) contains at most one support vertex and the global bound above suffices. Otherwise choose a support neighbor \(u\). With \(K=|\operatorname{supp}y\cap N[v]|\), the budget \(t=|\operatorname{supp}y|-58\) at \(u\) contains the nonnegative term \(K-2\): it is \(d_v-1\) if \(v\) is in the support, and \(k_v-2\) otherwise. In the latter case \(k_v=1\) is forbidden. Thus \(|\operatorname{supp}y|-K\ge56\).

Suppose an image word \(z\) of weight \(W\in[59,64]\) exists. Then \(Lz=\gamma\mathbf1\) since \(L^2=J\), and \(\gamma\ne0\) by the kernel bound. For **every** vertex \(v\), \(z-\gamma Le_v\) is a nonzero kernel word, and outside \(N[v]\) it agrees with \(z\). Therefore \(W-|S_z\cap N[v]|\ge56\) regardless of how many coefficients cancel *within* \(N[v]\). For \(k=\max_v|S_z\cap N[v]|\) the marked-column pair count independently gives
\[
k\ge\left\lceil W(W-1)/(58W-3250)\right\rceil.
\]
For \(W=59,60,61,62,63,64\) the right-hand side is respectively \(20,16,13,11,10,9\), each larger than \(W-56\). This excludes all six shells. The same inequalities allow \(W=65\) with \(k=8\) or \(9\); this argument does not decide that shell.

## The weight-65 shell is also empty: saturation would give an 8-Moore subgraph

Suppose \(W=65\) and scale \(Lz=\mathbf1\). The previous inequalities give \(8\le k\le9\). If \(k=8\), the pair inequality is equality because \(E=520\) and \(\binom{65}{2}=4E\). This would force \(e_S=0\) and every closed-neighborhood size to be 1 or 8. Then \(7\mid E\), false. Hence fix a center \(v\) with \(k_v=9\). The set \(T=S\setminus N[v]\) has exactly 56 points.

Root the graph at \(v\); its 57 branches each consist of one neighbor \(u\) and its 56 leaves at distance two from \(v\). A vertex of \(T\) covers exactly one leaf (in its closed neighborhood) in **each** fixed branch: in its own branch it covers itself, and in every other branch the unique length-two path to that branch's parent gives its one neighbor there. A leaf has no neighbor in \(N[v]\) other than its parent.

For any branch whose parent \(u\notin S\), the residual \(y=z-Le_v\) has value \(1\) at \(u\). Each of the 56 leaves must be covered by \(T\): an uncovered leaf has \(y=0\), and its only support neighbor would be \(u\), impossible. The 56 covers are therefore bijective. If a point of \(T\) is in this branch, its equation \(Lz=\mathbf1\) gives \(2z_x=1\); if it is outside this branch, the leaf it covers gives \(-z_x=1\). There are at least 48 such branches. Comparing two of them shows that **no** point of \(T\) lies in any of those branches, and all points of \(T\) have value \(-1\).

The points of \(T\) cannot all lie in one branch. Otherwise they comprise all 56 leaves of that branch, and their covers in any other branch are bijective: no leaf in another branch can have two neighbors from a common branch, by the absence of a four-cycle. At an occupied parent in another branch (there are at least eight occupied parents altogether), a leaf equation would then force its parent value to be zero. Thus \(T\) meets at least two branches. Now take any occupied parent \(u\) and its leaves. If the covers in this branch are bijective, at least one outside point of \(T\) covers a leaf, again forcing \(z_u=0\) since that point has value \(-1\). The covers cannot be bijective, so some leaf is uncovered, forcing \(z_u=-1\).

If \(v\notin S\), its nine neighbors in \(S\) all have value \(-1\), and \(Lz(v)=9\ne1\) mod 5. Thus \(v\in S\); its eight neighbors in \(S\) give \(2z_v+8=1\), i.e. \(z_v=-1\) too. The entire word is now \(-\mathbf1_S\).

For this constant-valued word, the support degrees are 3 or 8, while outside closed-neighborhood sizes are 1 or 6, by \(Lz=\mathbf1\) and \(k=9\). Let \(a\) count support degrees 8 and \(b\) count outside sizes 6. The incidence excess is \(520=195+5a+5b\), so \(b=65-a\). The closed-neighborhood pair count gives
\[
2080+(195+5a)/2=6(65-a)+36a+15b,
\]
whence \(a=65\). Thus the induced subgraph on \(S\) is 8-regular with girth at least five on \(65=8^2+1\) vertices. Its disjoint two-step branches exhaust all vertices, forcing diameter two. Its adjacency eigenvalues off the constants must then solve \(x^2+x-7=0\); their equal multiplicities (by irrational conjugacy) sum to 64, but the trace would be \(8-32\ne0\). Contradiction.

**The next possible image weight after 58 is at least 66.** This holds conditionally on existence of the Moore graph and supplies no conclusion about weight 66.
