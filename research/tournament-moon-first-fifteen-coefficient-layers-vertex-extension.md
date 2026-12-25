# The next five Moon layers from a strong vertex-extension defect bank
2026-12-25. Extends the [first ten odd-cycle coefficient layers](https://github.com/eliottcassidy2000/each-problem/commit/b9af545afffd620da76b0845fe22056aa1631d73), using a small extension bank rather than a full labelled order-eight census.

## All-order cutoff and literal insertion formula
By [Moon's theorem and Corollary 2.1](https://www.cambridge.org/core/services/aop-cambridge-core/content/view/5D7CCBE66AB07BB3F90F771D1CD3CD08/S0008439500052875a.pdf/on-subtournaments-of-a-tournament.pdf), every strong n-tournament has a strong (n−1)-subtournament, and each vertex lies on a cycle of every length 3..n; in particular the new vertex adds at least floor((n−1)/2) directed odd cycles. The sharp total lower bound is α₁≥floor((n−1)^2/4) as in the peer's proof. Thus α₁≤15 confines every nonsingleton SCC to at most 8 vertices (at 9 the lower bound is 16).
For an insertion v into a strong base B, let L_v(U) count Hamilton paths on a nonempty even-cardinality subset U of B whose first site is beaten by v and whose last site beats v. Then
    P_(B+v)(z)=P_B(z)+z Σ_(U even nonempty) L_v(U) P_(B−U)(z).
Proof: a pack either avoids v or has a unique cycle containing it; delete v to get the path on U, then the rest is an internal pack of the complement. The linear coefficient increment is the sum of the L_v(U); keep the actual support for higher coefficients. In particular an extension can be rejected by its new-cycle budget, and a parent with α₁>15−floor((n−1)/2) cannot pass the next n-step. This is independent of total number of other possible tournament labels. The recurrence needs a named base; it does not descend to P_B alone, as shown by the [five-site equal-P stock collision](https://github.com/eliottcassidy2000/math/commit/2f053cd3c669e4d9bc659cddab95899314d132d3).

## Exact small extension census
Start with the directed triangle, extend each retained canonical isomorphism class by each nonconstant contact word, reject nonstrong children or α₁>15, and canonicalize survivors by score-sorted vertex permutations. Sorting score blocks is safe because score is an isomorphism invariant; minimizing the complete arc word over all reorderings within each block is an exact canonical encoding. Full induction proves completeness because every eligible strong child admits at least one strong deletion and that parent's α₁≤15. No assumption of extension-invariance under unmarked packing polynomials.

| n | attempted contacts | passing contacts before dedup | distinct strong cores |
|---|---:|---:|---:|
|3|0|0|1|
|4|6|6|1|
|5|14|14|6|
|6|180|120|27|
|7|1674|44|13|
|8|1638|14|5|

Thus only 3512 contacts total, no enumeration of 2^28 labelled eight-site tournaments. At order8 the complete profile is (α₁,α₂)=(12,8) one class, (14,6) two classes, (15,5) two classes. All orders ≤8 have pack degree at most2. The exact retained order6 and order7 profiles, including earlier layers, are:
- n=6: (6,1): 1; (7,0): 2; (8,0): 1; (9,1): 2; (9,0): 2; (10,2): 1; (11,0): 2; (11,1): 2; (12,2): 1; (12,1): 3; (12,0): 2; (13,1): 2; (14,2): 3; (14,1): 2; (14,4): 1
- n=7: (9,3): 1; (10,2): 2; (11,1): 1; (12,0): 1; (13,0): 2; (13,2): 2; (14,3): 3; (15,0): 1
- n=8: (12,8): 1; (14,6): 2; (15,5): 2

Factor by SCCs and multiply the resulting finite polynomial alphabet with total α₁≤15. This now yields **578** different polynomials across all orders including singleton padding (sum layer sizes below). More precisely the new layers are:
|α₁| distinct P | distinct H | H values with multiple P (same layer) | min α₂ |
|---:|---:|---:|---:|---:|
|11|44|42|2|0|
|12|64|60|4|0|
|13|85|79|6|0|
|14|120|107|13|1|
|15|157|136|20|0|
The first ten layers reproduce the peer's 108 polynomials and same H-collision counts. In particular α₁=14 forces at least one disjoint pair; 11,12,13,15 can have none. This is a finite-coefficient strip across all board orders, not unrestricted Chan–Pak.

## Replay (exact integer masks)
```js
function strong(A){let n=A.length,F=(1<<n)-1;for(let rev of [0,1]){let s=1;while(true){let t=s;for(let i=0;i<n;i++)if(s>>i&1)t|=rev?((F^A[i])&~(1<<i)):A[i];if(t===s)break;s=t}if(s!==F)return false}return true}
function alpha(A,cap){let n=A.length,C=[];for(let r=0;r<n;r++){function go(v,U,l){if(l>=3&&(l&1)&&(A[v]>>r&1))C.push(U);if(C.length>cap)return;let x=A[v]&~U&~((1<<(r+1))-1);while(x){let b=x&-x;x^=b;go(31-Math.clz32(b),U|b,l+1);if(C.length>cap)return}}go(r,1<<r,1);if(C.length>cap)return null}let p=0;for(let i=0;i<C.length;i++)for(let j=0;j<i;j++)if(!(C[i]&C[j]))p++;return [C.length,p]}
function canon(A){let n=A.length,d=A.map(m=>{let k=0;for(let x=m;x;x&=x-1)k++;return k}),order=Array.from({length:n},(_,i)=>i).sort((a,b)=>d[a]-d[b]),best=Infinity;function go(k){if(k===n){let z=0;for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)z=2*z+((A[order[i]]>>order[j])&1);if(z<best)best=z;return}for(let j=k;j<n&&d[order[j]]===d[order[k]];j++){[order[k],order[j]]=[order[j],order[k]];go(k+1);[order[k],order[j]]=[order[j],order[k]]}}go(0);return best}
let old=[[2,4,1]],rows=[];for(let n=3;n<=8;n++){let next=new Map,attempt=0,passes=0,prof={};if(n===3)next.set(canon(old[0]),old[0]);else for(let A of old)for(let mask=1;mask<(1<<(n-1))-1;mask++){attempt++;let B=A.map((x,i)=>x|(((mask>>i&1)^1)<<(n-1)));B.push(mask);let a=alpha(B,15);if(!a||!strong(B))continue;passes++;let key=canon(B);if(!next.has(key))next.set(key,B)}for(let A of next.values()){let p=alpha(A,15).join(",");prof[p]=(prof[p]??0)+1}rows.push({n,attempt,passes,iso:next.size,prof});old=[...next.values()]}
let cores=[...new Set(rows.flatMap(x=>Object.keys(x.prof)))].map(x=>x.split(",").map(Number)),L=Array.from({length:16},()=>new Set());L[0].add("1");for(let a=0;a<=15;a++)for(let st of L[a]){let p=st.split(",").map(Number);for(let [b,c] of cores){if(a+b>15)continue;let q=Array(p.length+(c?2:1)).fill(0);for(let i=0;i<p.length;i++){q[i]+=p[i];q[i+1]+=b*p[i];if(c)q[i+2]+=c*p[i]}L[a+b].add(q.join(","))}}
console.log(rows,L.map(s=>s.size),L.reduce((x,s)=>x+s.size,0));
```

The [archive's sharp Moon bound audit](https://github.com/eliottcassidy2000/math/commit/2906eb01cf4848ecd63ea2cfd33b8318e0ff0a96) supplies the size budget, the [March complement theorem](https://github.com/eliottcassidy2000/math/commit/87533b9f8edbe2255f31a001ef9856b1eb6af4b0) explains the full residual support in the insertion formula, and the [strong wrap hidden beta register](https://github.com/eliottcassidy2000/math/commit/2f053cd3c669e4d9bc659cddab95899314d132d3) is a warning against compressing the canonical contact bank too early. Next upgrade: store the even-path endpoint polynomials to avoid repeating the full small cycle scan per contact, then move beyond the 16 threshold where 3-packs begin.
