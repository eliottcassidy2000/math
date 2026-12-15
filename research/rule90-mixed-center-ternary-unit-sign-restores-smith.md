# A signed unit, not just valuations, controls the mixed-weight ternary seam

The [constant-weight ternary gate](https://github.com/eliottcassidy2000/math/blob/d724314d08a5486fe6e13fc18a93016cdbb8c0c8/research/rule90-odd-center-all-prime-smith-ternary-parity-gate.md) needs visit parity only when both margins have valuation one. If the center weights vary by scale, that parity rule no longer accounts for all ties: equal **total** valuations can arise from compensating strict inequalities at different scales.

On the side-three block take any finite list C_j of odd center weights at successive dyadic scales. At the trivial chart the product is A=∏(C_j+2). At each primitive cubic root it is B=∏(C_j−1), since powers of two preserve primitivity. Set a=v₃(A), b=v₃(B). If a≠b, or if a=b but 3^(−a)A and 3^(−b)B differ mod 3, the sorted Smith exponents are
```
min(a,b)−1,  b,  a+b−min(a,b)+1.
```
When a=b and those normalized residues agree the list is [a,a,a]. The displayed branch has min(a,b)≥1: an unvisited weight has both margins units with equal residues, and a visit contributes at least one to both valuations.

The proof is the actual conductor fiber product of the trivial R chart and the primitive chart O=R[ξ] glued mod π=ξ−1. It gives cross column (B−A)/π and primitive ideal B O. A noncancelled tie or unequal valuation gives cross valuation 2min(a,b)−1 in O. This is its odd valuation basis direction; the coupled two-by-two determinant has valuation a+b over R, and the remaining primitive slot is b. A cancelled tie puts the cross column in B O and eliminates it.

The smallest useful witness here uses **two visits** in both examples. Weight lists (7,19) and (43,19) have exactly the same two individual margin valuation pairs, (2,1) and (1,2), and even their binary margin valuation pairs match scale by scale. But the first gives ternary slots [3,3,3] while the second gives [2,3,4]. After dividing the first margin of weight 43 by 9 the unit is 5 instead of 1. That changes the conductor bit though the valuation tracks are identical. Direct elimination gives the same separation on sides 9,27,81; the extra conductor layers increase the three distinguished exponents together in this particular example.

This is a mixed-weight statement at the ternary bottom seam, not a general mixed-weight all-prime theorem. It transfers the earlier principle of keeping a named overlap unit instead of just its valuation.

## Replay

```js
function centerSmith(N,m,p,K,C){
 const mod=p**K, norm=x=>(x%mod+mod)%mod;let row=Array(N).fill(0);row[0]=1;
 for(let j=0,d=1%N;j<m;j++,d=2*d%N)row=row.map((a,i)=>norm(C[j]*a+row[(i+d)%N]+row[(i-d+N)%N]));
 const A=Array.from({length:N},(_,i)=>Array.from({length:N},(_,j)=>row[(i-j+N)%N]));
 const vp=x=>{if(x===0)return K;let s=0;while(x%p===0){s++;x/=p;}return s;};
 function inv(a,b){let u=1,v=0;while(b){const q=Math.floor(a/b);[a,b]=[b,a-q*b];[u,v]=[v,u-q*v];}return u;}
 const counts={};
 for(let k=0;k<N;k++){
  let e=K,r=k,c=k;
  for(let i=k;i<N;i++)for(let j=k;j<N;j++){const h=vp(A[i][j]);if(h<e){e=h;r=i;c=j;}}
  if(e===K){counts[K]=(counts[K]??0)+N-k;break;}
  [A[k],A[r]]=[A[r],A[k]];for(let i=0;i<N;i++)[A[i][k],A[i][c]]=[A[i][c],A[i][k]];
  const pe=p**e,b=mod/pe,it=inv(A[k][k]/pe,b);
  for(let i=k+1;i<N;i++){const u=((A[i][k]/pe*it)%b+b)%b;for(let j=k+1;j<N;j++)A[i][j]=norm(A[i][j]-u*A[k][j]);}
  counts[e]=(counts[e]??0)+1;
 }
 return counts;
}

for(const n of [3,9,27,81])for(const C of [[7,19],[43,19]])console.log(n,C,centerSmith(n,2,3,10,C));
```
