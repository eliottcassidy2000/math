# Adaptive XOR degree is sharp on the Gilbreath charts through 15 million

On each listed finite chart the worst-case depth over **all** alternatives with its cap and parity supplied is exactly the Boolean degree. No mixed XOR is needed to attain the degree: ordinary adaptive coordinate reads suffice. This is distinct from certifying one genuine row or proving the cap.

| Prime prefix | Supplied cap-six depth | Exact adaptive XOR depth |
|---:|---:|---:|
| 10000 | 56 | 2830 |
| 100000 | 92 | 95064 |
| 1000000 | 141 | 895360 |
| 2000000 | 161 | 1451686 |
| 8000000 | 171 | 1451675 |
| 10000000 | 171 | 1451675 |
| 12000000 | 230 | 1451623 |
| 15000000 | 230 | 1451623 |

The [Boolean-degree lower bound](https://github.com/eliottcassidy2000/math/blob/ac50d76de309d3270c82750c98dfb12ade5f3d61/research/gilbreath_wall_adaptive_xor_degree_by_odd_interval_paths_20261215.md) and the [three-clause result](https://github.com/eliottcassidy2000/math/blob/cd01fd4fdbe4e96ea8b6622c0062d0661ca3c7b3/research/gilbreath-three-interval-parity-decision-exact-depth.md) provide the starting point. The matching upper bound below also applies to *any* number of residual clauses with a common point.

## Many clauses with one common point

Write the inclusion-minimal intervals as half-open [l_i,r_i), with both endpoints increasing, i=1,...,m. For m≥2 and a nonempty common core C=[l_m,r_1), the exact residual depth is max_i(r_(i+1)−l_i), for 1≤i<m. One interval just costs its own length.

For the lower bound in a common-core family, subfamilies with first/last selected indices i<j produce the single union [l_i,r_j), with multiplicity 2^(j−i−1). Thus only singleton and adjacent-pair unions occur with odd multiplicity. The longest adjacent pair dominates all singletons. A tree of XOR depth d has Boolean degree at most d, by multiplying the affine tests along accepting paths.

For the upper bound, first look for a separator in C; if found, all intervals pass. If C is zero, inspect right-hand bands B_i=[r_i,r_(i+1)) in increasing i. The first hit in B_i certifies intervals i+1 through m and none before; earlier bands were empty. The remaining intervals all pass exactly when [l_i,l_m) contains a separator. Read that one band if needed. A branch with a first hit in B_i thus costs at most (r_1−l_m)+(r_(i+1)−r_1)+(l_m−l_i)=r_(i+1)−l_i. With no right hit the last interval fails outright, and the cost r_m−l_m lies below the bound. This matches the degree even for highly unequal band widths.

## Branch only on the small initial seam

Forced leading bits are disjoint singleton checks and add their count. Disjoint residual families can be decided separately. Otherwise choose one elementary block between consecutive endpoint addresses; all its coordinates have the same incident intervals. Read it until a hit, at cost no more than its length. On a hit delete its incident clauses. On an all-zero result keep those clauses with the block removed. In both cases contract the now-unused block, retain only inclusion-minimal clauses, and recurse. The chart replay searches only splits satisfying
```
block length + max(degree after zero, degree after one) = current degree.
```
Every certificate leaf is either a common-core family as above, a terminal, or independent subproblems. We do **not** use equality of the degrees as a substitute for finding the subtrees. On the eight- and ten-million charts it suffices to query the first two seam cells where needed (positions 2 and 3 before contraction) and then use independent/common-core tests. On the 12- and 15-million charts the replay needs at most seven successive initial seam queries before those tests. The remaining large cost is coordinate information in just the selected wings, not an exhaustive row replay.

The same search succeeds on all 82,487 nonempty interval antichains on tape sizes 2 through 10, counted separately for each tape length. That is evidence, not a proof, that degree might always be tight. For a coordinate-only proof in general, one precise next condition is whether some coordinate belongs to every maximum-degree union monomial: a coordinate lowers both restriction degrees exactly when it has that property.

## Replay

The sieve uses only prime endings to regenerate the clause addresses at the independently established cap depths. The proof treats these as supplied cap/parity charts, not as cap certificates or an infinite wall argument.

```js
function minimize(I){return I.filter(([l,r],i)=>!I.some(([j,k],u)=>u!==i&&j>=l&&k<=r&&(j>l||k<r||u<i))).sort((a,b)=>a[0]-b[0]);}
function degree(I){const C=[];for(let i=0;i<I.length;i++){let p=new Uint8Array(I.length);p[i]=1;for(let j=i;j<I.length;j++){if(j!==i)for(let k=i;k<j;k++)if(I[j][0]<=I[k][1])p[j]^=p[k];if(p[j])C.push([I[i][0],I[j][1]]);}}C.sort((a,b)=>a[1]-b[1]||a[0]-b[0]);let dp=C.map(()=>0);for(let i=0;i<C.length;i++){const [a,b]=C[i];let best=0;for(let j=0;j<i;j++)if(C[j][1]<a)best=Math.max(best,dp[j]);dp[i]=b-a+best;}return Math.max(0,...dp);}
function cut(I,a,b,one){const f=x=>x<=a?x:x>=b?x-(b-a):a;let J=I.filter(([l,r])=>!one||l>a||r<b).map(([l,r])=>[f(l),f(r)]);if(J.some(([l,r])=>l>=r))return null;return minimize(J);}
function tree(I){
 if(!I?.length)return {D:0,cert:"terminal"};
 const D=degree(I);
 let j=I.findIndex(([l],j)=>j>0&&l>=I[j-1][1]);
 if(j>0){const a=tree(I.slice(0,j)),b=tree(I.slice(j));return a&&b?{D:a.D+b.D,cert:["split",I[j][0],a,b]}:null;}
 if(I.at(-1)[0]<I[0][1]){
   const p=Math.max(...I.slice(0,-1).map(([l],i)=>I[i+1][1]-l),I.length===1?I[0][1]-I[0][0]:0);
   if(D!==p)throw Error("common");
   return {D,cert:["common",I.length,I[0],I.at(-1)]};
 }
 const Q=[...new Set(I.flat())].sort((a,b)=>a-b);
 for(let j=1;j<Q.length;j++){const [a,b]=[Q[j-1],Q[j]],J0=cut(I,a,b,false),J1=cut(I,a,b,true);
  if(b-a+Math.max(degree(J0??[]),degree(J1??[]))!==D)continue;
  const x=tree(J0),y=tree(J1);if(x&&y)return {D,cert:["read",a,b,x,y]};
 }
 return null;
}

function wall(n,d){
 const lim=Math.ceil(n*(Math.log(n)+Math.log(Math.log(n))))+100,U=new Uint8Array((lim>>1)+1),v=new Uint8Array(n-1);
 for(let p=3;p*p<=lim;p+=2)if(!U[p>>1])for(let j=p*p;j<=lim;j+=2*p)U[j>>1]=1;
 let k=0;for(let p=3;p<=lim&&k<n-1;p+=2)if(!U[p>>1])v[k++]=(p>>1)&1;
 if(k!==n-1)throw Error("sieve");
 for(let h=1;h<v.length;h*=2)for(let a=h;a<v.length;a+=2*h)for(let j=a;j<Math.min(a+h,v.length);j++)v[j]^=v[j-h];
 const q=v.subarray(d),odd=[];for(let i=0;i<q.length;i++)if(q[i])odd.push(i);odd.push(q.length);
 const init=odd[0],I=[];
 let best=0,last=-1;
 for(let k=0;k+1<odd.length;k++){const a=odd[k],L=odd[k+1]-a;if(L<=best)continue;
  for(let i=best;i<L;i++){let x=Math.max(i,init),y=i+a;if(x===last)continue;last=x;I.push([x,y]);}
  best=L;
 }
 return {n,d,init,I};
}

const reference=[[10000,56,1,2829],[100000,92,2,95062],[1000000,141,1,895359],[2000000,161,6,1451680],[8000000,171,2,1451673],[10000000,171,2,1451673],[12000000,230,4,1451619],[15000000,230,4,1451619]];
for(const [n,d,k,D] of reference){
 const a=wall(n,d),I=a.I.slice(1).map(([l,r])=>[l,r+1]),t=tree(I);
 if(a.init+1!==k||!t||t.D!==D||degree(I)!==D)throw Error("depth "+n);
 console.log({n,d,forced:k,depth:k+D});
}

```
