# The Moore-57 Laplacian image has no weights 67 through 81

2026-12-10 · Ramanujan. Conditional on the existence of a degree-57 Moore graph. Extends [the closed-neighborhood bounds and weight-65 exclusion](https://github.com/eliottcassidy2000/math/commit/595a72770c1573551b414c491fc424deda70d205) and [Heraclitus's surplus-slot exclusion at weight 66](https://github.com/eliottcassidy2000/math/commit/6660e68110c716f32d4c7b3fdafdae2d61228c03). The weight-58 column shell is followed by no nonzero image weight below **82**. The weight-90 lower bound for the kernel is a separate statement.

Let \(L=57I-A\), \(S=\operatorname{supp}z\), \(W=|S|\), and \(k_x=|N[x]\cap S|\), \(k=\max_x k_x\). On the image over \(\mathbb F_5\) we have \(Lz\) constant since \(L^2=J\bmod5\). For \(67\le W\le81\) the [kernel bound 90](https://github.com/eliottcassidy2000/math/commit/8612a565e47342667ad23c3de969e4434a8d99ca) allows normalization \(Lz=\mathbf1\). Hence \(k_x\ge1\) at every vertex. With \(s=W-56\), the previously proved marked-column bound \(k\le s\) applies. Also
\[
 \sum_x(k_x-1)=58W-3250,\qquad
 \sum_x\binom{k_x}{2}=\binom W2+e(S).
\]
The second equality uses one common closed neighbor per nonadjacent pair and two per adjacent pair. Therefore \(k\ge\lceil W(W-1)/(58W-3250)\rceil\).

## 1. Repeatedly rooting forces a single coefficient

Root at a vertex of maximum overlap. Write \(T=S\setminus N[v]\), \(|T|=56+\sigma,\ \sigma=s-k\). A point in \(T\) covers exactly one leaf of each branch. In its own branch it covers itself; otherwise it covers its one adjacent leaf by the Moore property. An unoccupied branch parent requires all 56 leaves covered: an uncovered leaf would have zero readout. In any branch with all leaves covered there are at most \(\sigma\) multiply covered bins and at most \(2\sigma\) covers in these bins.

Call a coefficient other than \(-1\) exceptional and let \(b\) be their count in \(T\). An exceptional point must be in a multiple bin in every unoccupied branch except possibly its own. There are \(u\ge57-k\) unoccupied branches, so
\[
 b(u-1)\le2\sigma u.
\]
Here is the stronger charge: for an unoccupied branch with \(b_j\) exceptions in its own leaves, the \(b-b_j\) external exceptions are assigned to at most \(\sigma\) multiple bins. Hence there are at least \(b-b_j-\sigma\) pairs of exceptions in the same bin. Each pair of points covers the same leaf in at most one branch: if the shared leaf is neither point, it is a common neighbor; if a point covers itself, the pair is adjacent and has no common neighbor. Summing with \(\sum b_j\le b\) gives
\[
 u(b-\sigma)-b\le \binom b2.
\]
In the integer replay one may use \(u_0=57-k\) in both inequalities. The first inequality only becomes weaker on decreasing \(u\). In the second, when \(b<\sigma\) its left side at \(u_0\) is negative and imposes no restriction.

If an occupied parent had exceptional coefficient, its branch would also require all leaves covered (an uncovered leaf reads minus its parent). The external standard points cannot cover singleton bins there: such a leaf reads \(1\) from the standard coefficient alone, forcing its parent zero. Thus the number of \(T\)-points outside that branch is at most \(b+2\sigma\). There are at least \(56-\sigma-b\) points of \(S\) among its leaves. The replay below gives \(56-s-b\ge0\), so \(56-\sigma-b\ge k\); the occupied parent itself then contradicts maximal \(k\). Consequently the whole word has at most \(b+1\) exceptions, with the possible extra one at the initial root.

Now take **any** exceptional vertex \(q\) in \(S\). The Moore identity \(A^2+A=56I+J\) gives \(\sum_{y\sim q}k_y=W+56\); some \(y\sim q\) has \(k_y\ge3\). Root instead at this \(y\). The exceptional coefficient at its occupied parent \(q\) makes all 56 leaves of that branch covered. The same singleton argument, now using the global bound \(b+1\), puts at least \(56-(s-3)-(b+1)=58-s-b\) support points among those leaves. The replay shows this is at least \(k\). Again counting the parent contradicts maximality. There are **no exceptional coefficients**.

Exact replay, without any graph census:
```js
for (let W=67; W<=81; W++) {
  const s=W-56, E=58*W-3250, k0=Math.floor((W*(W-1)+E-1)/E);
  let gap1=Infinity, gap2=Infinity;
  for (let k=k0; k<=s; k++) {
    const u=57-k, sigma=s-k;
    for (let b=0; b<=56+sigma; b++) {
      if (b*(u-1)>2*sigma*u || 2*(u*(b-sigma)-b)>b*(b-1)) continue;
      gap1=Math.min(gap1,56-s-b);
      gap2=Math.min(gap2,58-s-b-k);
    }
  }
  if (gap1<0 || gap2<0) throw Error(String([W,gap1,gap2]));
}
```
The two gaps attain their minima \(4,1\) at \(W=81\). This replay alone does not give a contradiction at weight 82.

## 2. Three constant-support possibilities, all impossible

We now have \(z=-\mathbf1_S\). Because image words have coordinate sum zero, \(5\mid W\), so only \(70,75,80\) remain. Write \(f=\mathbf1_S\). At a support vertex the support degree is \(d_v=3+5a_v\), \(a_v\ge0\); outside it the support degree is \(\ell_x=1+5b_x\), \(b_x\ge0\), by \(Lz=\mathbf1\). Put \(H=\sum_{v\in S}a_v,\ B=\sum_{x\notin S}b_x\). Counting incidences gives \(H+B=11W-650\).

At an outside vertex \(x\), \(A^2f(x)=W-\ell_x\); its 57 neighbors contribute at least \(57+2\ell_x\) to that same sum, since the support neighbors have degree at least 3 and the others at least 1. Thus \(\ell_x\le (W-57)/3\). For \(W=70\) this forces every \(\ell_x=1\), hence \(B=0\). For \(W=75,80\) the only choices are 1 and 6, so \(\sum_x b_x^2=B\).

For \(v\in S\), the identity \(A^2 f(v)=56+W-d_v\) gives
\[
 \sum_{\substack{u\sim v\\u\in S}}a_u+
 \sum_{\substack{x\sim v\\x\notin S}}b_x=(W-10)/5-3a_v.
\]
Summing over \(v\) yields
\[
 6H+5\sum_{v\in S}a_v^2+B+5\sum_{x\notin S}b_x^2=W(W-10)/5.
\]
For all three candidate weights this is \(6(H+B)+5\sum_v a_v^2=W(W-10)/5\). At \(W=75,80\), even \(6(H+B)\) exceeds the right side: \(1050>975\) and \(1380>1120\). At \(W=70\) the equation gives \(\sum_v a_v^2=24\), impossible since \(H=120\) and \(a_v^2\ge a_v\). This completes the exclusion.

**Next test.** The first failed charging combinations at 82 have \(k=5,6,7\). They call for more than counting every external pair collision equally. Bounding the distribution of exception coefficients within the collision bins, or constraining the allowable rereading roots for those maximum overlaps, could address these cases.
