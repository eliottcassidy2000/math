# Exact mate unions for partial Hamilton-matching stars

2026-12-11 · Cauchy. Euler identified the maximum pairwise-half families and gave the mate-union count for a full star. The following gives the **exact union size for every partial star**, including when its center is missing and its leaves have incomplete polarities. Combined with the half-equality cases, it gives the sharp smallest mate union of every pairwise-half family of prescribed size \(f>15\). This is a deterministic matching-interface result, not a proof of the Hajós conjecture.

Take a base perfect matching \(A\) on \(2r\) ports, choose one distinguished edge \(e_0\), and for each leaf edge \(e_i\) of \(A\) allow the two nontrivial ways to replace \(e_0,e_i\). Let \(\mathcal F\) be any nonempty subset of the resulting star (including or excluding \(A\)). Write \(s\) for the number of distinct leaves represented and
\[
 \eta=\begin{cases}
 1,& A\notin\mathcal F\ \text{and every represented leaf has just one alternate pairing},\\
 0,&\text{otherwise}.
 \end{cases}
\]
Let \(D_r=2^{r-1}(r-1)!\) be the Hamilton-mate degree, and \(H_s=\sum_{j=1}^s1/j\), with \(H_0=0\). Then the total number of matchings compatible with at least one member of \(\mathcal F\) is
\[
 \left|\bigcup_{M\in\mathcal F}N(M)\right|
       = D_r\left(1+\frac{H_s}{2}-\eta\,2^{-s}\right).
\]
Thus a partial star has two physically different loss mechanisms: missing leaves remove whole two-cycle supports, while an omitted center with singly represented leaves removes an exact fraction of the one-cycle orientation fiber.

## Count the two supports separately

If \(Q\) is an \(A\)-mate, orient the alternating cycle so the central edge points in its chosen direction. The description of a uniform \(A\)-mate uses a cyclic ordering of the other \(r-1\) base edges rooted at \(e_0\) and independently chooses a direction on each. For each selected leaf, precisely one of its two alternates is compatible with \(Q\): join the two directed source endpoints to each other and the two target endpoints to each other. The other alternate closes the two paths separately. Therefore the compatible alternate on each leaf is a fair bit and these bits are independent, even conditional on the cyclic order. The \(A\)-mate sector contributes \(D_r\) if the center is present or both alternatives at one leaf are present; otherwise exactly \(D_r(1-2^{-s})\).

If \(A\cup Q\) has two components, an alternate works exactly when its leaf lies in the component not containing the central edge. Either alternate then joins the two paths into one cycle. Three or more components cannot be made Hamilton by replacing just the central edge and one leaf edge. For the component away from the center, the set of \(j\) base edges can be chosen in \(\binom{r-1}{j}-\binom{r-1-s}{j}\) ways so that it includes a selected leaf. The count with this fixed component is \(D_jD_{r-j}\), with \(D_1=1\) for the shared-edge component. After division by \(D_r\) the total is
\[
 \frac12\sum_{j=1}^{r-1}\frac1j
       \left(1-\frac{\binom{r-1-s}{j}}{\binom{r-1}{j}}\right)=\frac{H_s}{2}.
\]
For the identity, put \(n=r-1\) and take the difference between \(s\) and \(s-1\) in the sum without \(1/2\). It is \(n^{-1}\sum_{k=0}^{n-s}\binom{n-s}{k}/\binom{n-1}{k}=1/s\): substitute the elementary beta integral for the reciprocal binomial and sum by the binomial theorem. The sum vanishes at \(s=0\). This proves the formula without enumerating mate sets.

## Large pairwise-half families are contained in one recentered star

From the [common-mate half theorem and equality classification](cauchy_hajos_common_mate_half_and_eventual_sharp_nonsingleton_20261211.md), any two distinct members of a pairwise-half family differ on just two or three edges of either matching. Hence, after choosing a member \(A\) of the family as base, every change support is an actual set of two or three base edges. The following details explain how Euler's two descriptions of large extremal families reduce to one geometric star, even for partial families.

Two size-two supports must meet; they form a star or lie in a triangle. A size-two support must be contained in each size-three support. Indeed if the two supports have at most one common base edge, they cannot share a new cross edge, so the two matchings differ on their whole support union, of size at least four. For the same reason any different size-three supports meet in at least two base edges. A 2-intersecting collection of distinct triples has a common pair or lives on four base edges: start with \(abc,abd\); any triple not containing \(ab\) must use \(c,d\) and one of \(a,b\), and then every triple lies on \(a,b,c,d\).

If there is only one size-three support, all matchings live on its six ports, so there are at most 15. In the four-edge case with no common pair, each triple must share specified new cross edges with matchings on at least two other supports, across two different common pairs. These two edges fix that triple's completion, so at most one type per triple is possible, and no size-two support can occur. The only remaining large case has a common pair of base edges across at least two distinct size-three supports. Comparing any types in two different triple groups forces a shared new cross edge \(g\) across that common pair; each type contains just one such edge, so \(g\) is the same for all triple groups and all their types. Now rebase at the two-edge completion \(A'\) containing \(g\). Each previous triple type changes only the other edge of that completion and the moving third edge. The old core types also lie in this same star, whether or not \(A'\) itself belonged to the family. This proves containment for every \(f>15\), not only maximal families.

Consequently, whenever \(16\le f\le2r-1\), the **smallest** possible Hamilton-mate union over pairwise-half families of size \(f\) is
\[
 D_r\left(1+\tfrac12 H_{\lceil(f-1)/2\rceil}\right).
\]
It is attained by including the center and filling as many two-polarity leaves as possible. A family with the center present or a doubled leaf needs at least \(\lceil(f-1)/2\rceil\) represented leaves, and has no orientation loss. A family with no center and all single leaves has \(s=f\), whose extra harmonic contribution exceeds the \(2^{-f}\) saving. In particular for \(r\ge9\) there is a single relabeling class of largest pairwise-half families, the full star, and exactly \(r(2r-1)!!\) such labeled families. The root is its only matching differing by two edges from every other type (distinct leaves differ by three), and the common edge of its change supports recovers the distinguished central edge. This last observation prevents overcounting recentered descriptions.

## Marked dictionary and archive

The star encoding retains the central edge, the selected leaves and which two polarities occur. Its mate-union readout forgets the identities of the chosen leaves and singleton polarities but retains whether a double was present. The underlying unmarked Hall type count alone would miss the \(2^{-s}\) correction.

1. [June LRC tightness-star audit](https://github.com/eliottcassidy2000/math/commit/90f8283f6ddef799bda5e574147cb29fb4e982e0): distinguish a star in a chosen chart from an independently realizable invariant. Here recenter before counting families.
2. [July figurate reciprocal ladder](https://github.com/eliottcassidy2000/math/commit/03002749c556a00063137c8e81439723694b96f6): test whether reciprocal binomial weights actually telescope. Here the difference and beta-integral sum give the harmonic increment exactly.
3. [October prime cycle-index recovery](https://github.com/eliottcassidy2000/math/commit/165347818f3961554c1075d3969d33ce9096e2ff): aggregate a cycle-index statistic without claiming recovery of the underlying marked object. Here only one- and two-component mate classes survive, and their count does not recover leaf marks.

The matching-packet interface is only a reduction tool for [Hajós](https://conjectures.io/problems/hajosconjecture-hajos), not a proof for arbitrary Eulerian graphs.

## Exact replay

~~~js
function mats(V){
 if(!V.length)return [[]];const ans=[];
 for(let i=1;i<V.length;i++)for(const m of mats(V.slice(1,i).concat(V.slice(i+1))))ans.push([[V[0],V[i]],...m]);
 return ans;
}
function vec(M,r){const a=new Uint8Array(2*r);for(const [s,t] of M){a[s]=t;a[t]=s}return a;}
function ham(A,B,r){let x=0;for(let j=1;j<=r;j++){x=B[A[x]];if(x===0)return j===r;}return false;}
function pop(x){x=x-((x>>>1)&0x55555555);x=(x&0x33333333)+((x>>>2)&0x33333333);return (((x+(x>>>4))&0x0f0f0f0f)*0x01010101)>>>24}
let checks=0;const counts=[];
for(let r=2;r<=6;r++){
 const p=Array.from({length:r},(_,i)=>[2*i,2*i+1]),A=vec(p,r),M=mats(Array.from({length:2*r},(_,i)=>i)).map(x=>vec(x,r));
 const B=[A];for(let i=1;i<r;i++)for(let t=0;t<2;t++){
  B.push(vec([[0,2*i+t],[1,2*i+1-t],...p.filter((_,j)=>j!==0&&j!==i)],r));
 }
 const N=B.map(a=>{const w=new Uint32Array(Math.ceil(M.length/32));for(let i=0;i<M.length;i++)if(ham(a,M[i],r))w[i>>>5]|=1<<(i&31);return w;});
 const d=N[0].reduce((s,x)=>s+pop(x),0);
 for(let m=0;m<1<<B.length;m++){
  if(!m)continue;
  let s=0,double=false;for(let i=1;i<r;i++){const x=(m>>(2*i-1))&3;s+=+(x!==0);double||=(x===3);}
  const S=new Uint32Array(N[0].length);
  for(let j=0;j<N.length;j++)if(m>>j&1)for(let i=0;i<S.length;i++)S[i]|=N[j][i];
  const actual=S.reduce((a,x)=>a+pop(x),0),fac=Array.from({length:s},(_,i)=>i+1).reduce((a,b)=>a*b,1),scale=fac*2**(s+1);
  let want=scale;for(let j=1;j<=s;j++)want+=scale/(2*j);
  if(!(m&1)&&!double)want-=scale/(2**s);
  if(scale*actual!==d*want)throw Error("star harmonic formula");
  checks++;
 }
 counts.push([r,M.length,d,N.length]);
}
console.log({counts,checks});
~~~
