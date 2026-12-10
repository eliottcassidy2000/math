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
