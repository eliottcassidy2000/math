# Marked cancellation lowers the affine-tail exponent

In the [one-variable affine-tail problem](https://github.com/eliottcassidy2000/math/blob/814143aac5e6ca4efbe6470c0d42af10ba8cb4d6/research/weil-gilbreath-affine-tail-dyadic-spacing-bound.md), keep each slope-one debt as a sum of *named* constant cells. The same cell cancels when two debts are subtracted. The remaining variables need not be independent. With fixed heights in [0,M], a uniform threshold of **481M** suffices through depth 33. The previous safe bound was 53,729M. This is an upper bound, not the exact optimal threshold.

At an unequal-slope comparison, add the named low cell to the high debt map. At a high-high comparison, subtract the two maps, combine identical names, and bound the difference by the larger of the positive and negative weighted totals, with each low cell's already established upper bound as weight. A low-low comparison uses the larger parent bound. The formal values agree with the true ones whenever x clears every high debt in the cone. The replay covers every position of the single high seed within each cone.

For all-depth bounds, take a dyadic block L. With initial fixed heights at most 1, let H be the replay's largest debt through L and Q its largest low value at L. At depth divisible by L, high sites are spaced at least L by the mod-2 Pascal identity. If old debts are at most b and old lows at most c, each cone through L−1 sees at most one high seed, so subtract that seed's old debt from x and use the one-seed replay. At the L-th fold an extreme singleton costs at most Lc new debt along its extreme path. An interior singleton gives low at most Qc, because both parents see the same seed. The only two-seed cone has the two seeds at its extreme ends, and the parent debts both lie in [0,b+(L−1)c], by their extreme paths. A seedless cone stays below c.

Thus the transfer (b,c) → (b+Lc, b+max(Q,L−1,1)c) is valid, and x ≥ b+max(H,L)c safeguards even intermediate comparisons. The dominant eigenvalue λ gives an O(M λ^(depth/L)) threshold. At L=8, (H,Q)=(9,7), giving base (4+√17)^(1/8)<1.300. At L=256, (H,Q)=(702653446037749,572992752791200), giving base <1.142. For the last bound λ<Q+1 since Q>L, and the replay verifies the comparison using exact powers. This bounds the affine aperture, not the actual prime wall.

```js
function census(n){const max=(a,b)=>a>b?a:b;const C=Array(2*n+1).fill(1n);let p=Array.from({length:2*n+1},(_,i)=>i===n?new Map():i), rows=[];const add=(a,b,s)=>{let z=new Map(a);for(const [j,u] of b)z.set(j,(z.get(j)||0)+s*u);return z};const bound=a=>{let u=0n,v=0n;for(const [j,k] of a){if(k>0)u+=BigInt(k)*C[j];if(k<0)v-=BigInt(k)*C[j]}return max(u,v)};for(let j=1;j<=n;j++){let q=[],l=0n,h=0n;for(let i=0;i<p.length-1;i++){let a=p[i],b=p[i+1],A=typeof a==="object",B=typeof b==="object";if(A!==B){let z=add(A?a:b,new Map([[A?b:a,1]]),1);q.push(z);h=max(h,bound(z));}else{let z=A?bound(add(a,b,-1)):max(C[a],C[b]);q.push(C.length);C.push(z);l=max(l,z);}}p=q;rows.push([h,l])}return rows}
const A=census(33), B=census(256);
const H=r=>r.reduce((v,[h])=>v>h?v:h,0n);
if(H(A)!==481n || A.at(-1)[0]!==33n) throw Error('depth 33');
if(H(B)!==702653446037749n || B.at(-1)[1]!==572992752791200n) throw Error('block 256');
if(1142n**256n <= (B.at(-1)[1]+1n)*1000n**256n) throw Error('rate');
```
