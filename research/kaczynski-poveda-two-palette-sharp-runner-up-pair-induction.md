# Sharp runner-up two-address tournament palette count
2026-12-22. Complete the non-extremal induction left open by Q's runner-up proposal and [Riemann's extremal theorem](https://github.com/eliottcassidy2000/math/commit/6e4deeba916ad780961b573efb2f9404bb534b2d). For a strongly connected tournament T, F(T) counts unordered partitions into two transitive shores (equivalently both labels unavoidable on every infinite directed walk). Write M_n=2^(n−2)+1 for the unique extremal chain-plus-two-singletons class. Then:

**Theorem.** For every n≥5 the exact second-largest value is R_n=3·2^(n−4)+2. In addition:
(A) every old pair of vertices is monochromatic in some valid palette whenever F(T)≥R_n−1;
(B) every pair is monochromatic in at least two valid palettes whenever F(T)=R_n.
The auxiliary pair statistics, not palette count alone, close the induction. No classification of all runner-up isomorphism classes is claimed.

## Base n=5
The following exhaustive labeled census (1024 orientations) gives, by F and minimum pair-monochromatic count, the exact multiplicities
```
F   min count : labeled count
5      1:24
6      0:40, 1:120
7      2:120
8      2:120
9      1:120
```
So R_5=8 and (A),(B) hold.

```js
let n=5,E=[];for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)E.push([i,j]);
let hist={};
for(let m=0;m<2**E.length;m++){
 let A=Array(n).fill(0);
 for(let k=0;k<E.length;k++){let[u,v]=E[k];if(m>>k&1)A[u]|=1<<v;else A[v]|=1<<u}
 let S=1;for(let k=0;k<n;k++)for(let i=0;i<n;i++)if(S>>i&1)S|=A[i];
 let R=1;for(let k=0;k<n;k++)for(let i=0;i<n;i++)if(A[i]&R)R|=1<<i;
 if(S!==31||R!==31)continue;
 let tri=[];
 for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)for(let k=j+1;k<n;k++)if(
  ((A[i]>>j&1)+(A[i]>>k&1))===1&&((A[j]>>i&1)+(A[j]>>k&1))===1&&((A[k]>>i&1)+(A[k]>>j&1))===1
 )tri.push(1<<i|1<<j|1<<k);
 let F=0,cnt=E.map(()=>0);
 for(let c=0;c<16;c++){let b=c<<1;if(tri.some(t=>(b&t)===0||(b&t)===t))continue;F++;E.forEach(([u,v],j)=>{if((b>>u&1)===(b>>v&1))cnt[j]++})}
 let q=Math.min(...cnt);(hist[F]??={})[q]=((hist[F]??{})[q]||0)+1;
}
console.log(hist);
```

## Induction with a nonextremal predecessor
Choose a vertex v whose deletion U=T−v is strongly connected, by the strong tournament deletion lemma used in the extremal proof. Every valid unordered old palette has exactly two prospective extensions (normalize the color of one old vertex); let L=2F(U)−F(T) count the forbidden extensions. Every monochromatic old pair participating with v in a cyclic triangle kills at least one prospective extension, with distinct old palettes killing distinct extensions. There is such a triangle by strong connectivity.

Use R_n=2R_(n−1)−2. If F(U)≤R_(n−1)−2, then F(T)≤R_n−2, so neither the runner-up nor the near-runner auxiliary claims apply. If F(U)=R_(n−1)−1, use (A) on that old pair to force L≥1; hence F(T)≤R_n−1. If F(U)=R_(n−1), use (B) to force L≥2 and obtain F(T)≤R_n.

For the auxiliary claims suppose F(T)≥R_n−1. In the first near-max old case F(U)=R_(n−1)−1, necessarily L≤1. Any old pair thus retains at least 2·1−1=1 monochromatic extensions. In the second case F(U)=R_(n−1), necessarily L≤3, so any old pair retains ≥2·2−3=1. If equality F(T)=R_n holds, only the second case is possible and L=2, retaining ≥2. For a new pair {v,u}, every old palette has exactly one prospective extension making v the same color as u, so its monochromatic count is at least F(U)−L≥2 in all these cases (n≥6). This proves both auxiliary claims whenever U is nonextremal.

## Induction with the extremal predecessor
Write U=A→b→c→A, A a transitive chain of size m=n−3. With b normalized to zero, there are 2^m ordinary palettes (c=1, A arbitrary) and one special palette (b=c=0, all A=1). Let h=2^(m−1). The old monochromatic pair counts are:
  anchors b,c: 1 (special only);
  A-anchor: h (ordinary only);
  distinct A sites: h+1 (h ordinary, special).
Any nonextremal T has at least one new cyclic triangle with a nonanchor old pair, because if all new triangles use b,c then v joins the transitive chain as in the extremal equality proof. Such a pair kills at least h extensions, hence F(T)≤2(2^m+1)−h=R_n.

If T is extremal, (A) holds directly. Otherwise suppose F(T)≥R_n−1, so L≤h+1. Any old pair other than b,c retains ≥2h−(h+1)=h−1≥1 extensions (n≥6); if F(T)=R_n, L=h exactly and these pairs retain ≥h≥2. A new pair retains ≥F(U)−L≥h≥2.

Only the old anchor pair b,c needs care. It is monochromatic exactly in the special palette. BOTH of that palette's prospective extensions could be killed only if some new cyclic triangle uses b,c (forcing v to color 1) AND another uses two A sites (forcing v to color 0). But the latter pair already kills h ordinary extensions plus one special; the anchor pair then kills the other special, totaling h+2>L. So at least one special extension remains, proving (A). For equality F(T)=R_n, a nonanchor triangle is necessary and kills ≥h ordinary or h+1 total. An A-pair triangle is impossible because h+1>h; an A-anchor triangle kills h ordinary. No anchor triangle can coexist, since it would additionally kill a special extension and exceed L=h. Hence the special palette retains both extensions, proving (B) for b,c.

This closes the all-size induction.

## Sharp construction with unambiguous orientation
Start from the extremal predecessor U of order n−1 as above. Orient the transitive chain earlier→later, and let a be its last vertex. Add v with v→a and x→v for every other old vertex x (including both anchors b,c). Its only cyclic triangle through v is v→a→b→v: every chain vertex earlier than a and anchor c beat a, while a beats b. Thus the extension loses exactly h palettes (the old monochromatic A-anchor count). T is strongly connected because U is strong and v has both an in-neighbor and an out-neighbor in U. Therefore F(T)=2(2^m+1)−h=R_n. For n≥5, R_n<M_n, so it is a genuine runner-up.

This settles the gap in the naive palette-only induction: a near-extremal predecessor has at least one equal-pair extension everywhere, and a true runner-up has at least two. These small named fiber counts compose even when the global identity of the runner-up varies. The proof does not imply a result about Hamiltonian path counts or classifies the ordinal limit of all such tournaments.
