# The full omission-book repair frontier and its cap-saturating rigidity

This completes the [variable-floor edit theorem](https://github.com/eliottcassidy2000/math/blob/92b6b65bc29a195f510a3a6928c5c1761ee26b21/research/heraclitus-erdos-omission-book-variable-floor-edit-square-root-transition.md) beyond its hypothesis 2t<r. In the same complete two-shore omission host, for **every** r≥2 and t≥1 the exact minimum number of named edits from a maximum-floor book to all pages in [m−t,m+1] is
```
max(r, 2r−t−min(t,floor(r/t))).
```
Every optimal endpoint places the original low–low spine exactly at the upper cap m+1. In particular the edit floor is r and it is first reached at t=r−1 for r≥5; it is first reached at t=1,2,2 for r=2,3,4 respectively. For r≥5 the first plateau forces the two marked margin increases to be r−1 and 1, in either order. This is a finite host theorem, not an unrestricted resolution of Erdős #600 or #1033.

## Bound without a small-slack assumption

Keep the prior notation: the high–high block initially consists of ones; the marked (0,0) cell holds r labels; the mixed arms are empty. At the endpoint let the two marked margins be r+p,r+q and the marked cell hold x=p+q−h. The cap gives h≥0, and the floor row-sum bound gives p,q≤t+1, with h≥1 if either equals t+1. There are at least r+h labels leaving the high–high block, and at least max(0,r−x) labels leaving the marked cell. Hence the edit count is both ≥r+h and ≥2r+2h−p−q. The latter inequality does **not** require x≤r.

If p,q>0, there is at least one high margin at most r on each side. The cap forces every high margin on both sides to be at least r. There are at least p and q high margins equal to r on the two sides, since the old high-margin totals lost p and q. Their crossing cells are forced to be zero. Consequently pq≤r+h, because the whole high block loses only r+h mass from its original all-ones state.

Put M=t+min(t,floor(r/t)), the largest sum of nonnegative p',q'≤t with p'q'≤r. This expression follows by minimizing the product at a fixed sum inside the square. For p≤0 or q≤0, directly p+q−2h≤t. For h=0, the two positive margins themselves are feasible for M. Otherwise clamp them to t. When no clamp is needed, reduce an axis further by at most h, if necessary, until the product is ≤r. When at least one clamp is needed the positive product has already dropped at least one, so at most h−1 further decrements are needed. In every case p+q−2h≤M, giving the bound together with r.

## Attainment all the way to the plateau

If M≤r, select P=t and Q=min(t,floor(r/t)). If M>r, then t≥r for r≥2 (for 2≤t≤r−2, t(r−t)≥r when this interval is nonempty; check t=1 and t=r−1 directly). Select P=r−1 and Q=1 in this case. We have P,Q≥1, P+Q≤r and PQ≤r. The rectangle-and-matching construction from the earlier proof uses precisely those inequalities: its cyclic matching shift by Q avoids the deleted P×Q rectangle since P+Q≤r, and it provides r−PQ extra deletions outside that rectangle. It leaves P+Q labels in the marked cell, puts the missing labels on the arms, and gives floor at least m−max(P,Q), cap m+1, and cost 2r−P−Q. This attains max(r,2r−M). At t=0 the old maximum-floor configuration is unique up to marks and misses the cap, so no repair at that floor is possible.

## Why every optimum saturates the marked cap

At the plateau, h=0 follows from r+h≤cost=r. Below the plateau, equality in the lower-bound proof requires p+q−2h=M and equality of label movement. If h≥2, the clamping/decrement argument loses at most h+1<2h units of margin sum; with no clamp it loses at most h. If h=1 and at most one clamp is needed, it loses at most one unit. Nonpositive marked increments cannot give equality either. Thus the only possible exception is h=1 and p=q=t+1.

In that exception the marked page is m. Each marked row/column has room for exactly t total surplus above the imposed floor m−t, all of which is already used by this page. So every mixed-arm page is m−t. For a high column with margin C_j, the page on its marked arm is m−t exactly when that arm contains C_j−r omissions. In particular a deficient column C_j=r has an empty marked arm, so its whole quota comes from high–high cells. Equality in the labeled-edit lower bound also forbids any labels moving into or within the high block: its net loss is r+h and every one of those movements was separately charged. Hence every high–high cell is at most one. The deficient column then needs exactly one missing cell there, but has at least p=t+1≥2 forced zero crossings. Contradiction.

Finally at the first plateau for r≥5, h=0, x≥r, and p,q≤t=r−1 force two positive increments. Since pq≤r and p+q≥r, if both were ≥2 their product would be ≥2(r−2)>r. Thus the increments are exactly 1 and r−1. The exceptional plateau dates for r<5 follow from the formula.

## Construction replay

The following checked 1,401 cases crossing the square-root threshold, half-width and full plateau, through r=150.

```js
function test(r,t){const n=r+2,N=n*(n-1)-1,m=(r+1)*r,P0=t,Q0=Math.min(t,Math.floor(r/t)),P=P0+Q0<=r?P0:r-1,Q=P0+Q0<=r?Q0:1;
const a=Array.from({length:n},()=>new Int16Array(n));a[0][0]=P+Q;for(let i=1;i<n;i++)for(let j=1;j<n;j++)a[i][j]=1;
for(let i=1;i<=P;i++)for(let j=1;j<=Q;j++)a[i][j]=0;
for(let i=1;i<=r-P*Q;i++)a[i][1+(i-1+Q)%(r+1)]=0;
for(let i=1;i<n;i++)a[i][0]=r+1-a[i].reduce((s,v)=>s+v,0)-Number(i<=P);
for(let j=1;j<n;j++){let s=0;for(let i=1;i<n;i++)s+=a[i][j];a[0][j]=r+1-s-Number(j<=Q)}
const C=new Int16Array(n),R=a.map(b=>b.reduce((s,v)=>s+v,0));let k=0;
for(let i=0;i<n;i++)for(let j=0;j<n;j++){if(a[i][j]<0)throw Error();C[j]+=a[i][j];k+=Math.max(0,(i&&j?1:!i&&!j?r:0)-a[i][j]);}
if(R.reduce((s,v)=>s+v,0)!==N||k!==Math.max(r,2*r-t-Q0))throw Error("mass");
for(let i=0;i<n;i++)for(let j=0;j<n;j++){let h=N-R[i]-C[j]+a[i][j];if(h<m-t||h>m+1)throw Error("page");}
if(N-R[0]-C[0]+a[0][0]!==m+1)throw Error("mark");
}
let count=0;for(let r=2;r<=150;r++)for(const t of new Set([1,Math.ceil(Math.sqrt(r)),Math.floor(r/2),Math.ceil(r/2),Math.max(1,r-2),r-1,r,r+1,2*r,5*r])){test(r,t);count++}
if(count!==1401)throw Error("coverage");
```
