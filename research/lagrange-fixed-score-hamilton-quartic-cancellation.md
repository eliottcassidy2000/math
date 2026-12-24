# Hamilton degree four collapses on regular tournaments

Let S be the tournament's skew sign matrix, s=S1 its named score vector, and W4 the degree-four Walsh part of H/(n!/2^(n−1)). Then for a function C depending only on the scores,
```
(n)_4 W4 = C(s) − ||Ss||² + 2 <s∘s,Ss>.
```
In particular the degree-four term has **exactly zero conditional variance on the regular slice** for every order. There is no nondegenerate degree-four fluctuation there: the first possible surviving degree is at least six. The formula is an exact statistic reduction on arbitrary fixed score classes; it does not give an asymptotic on a nonregular slice.

The [even-block expansion](https://github.com/eliottcassidy2000/each-problem/commit/9f0a68ce37f30c084df1978ad75c44dbb35dec38) leaves precisely a four-edge path, or two vertex-disjoint two-edge paths. Denote by L the weighted sum of ordered simple four-edge paths (weight product of skew entries). For each triple T let w(T) be the sum of its three two-edge path products, with each path counted up to reversal. Thus w(T)=3 on cyclic triples and −1 on transitive triples. Put D=Σ_{unordered disjoint T,U}w(T)w(U). The level-four numerator is L+4D: each even path component may be oriented in either geometric direction before compressing it.

## Four-edge path term

Allowing repeats in L gives 1ᵀS⁴1=||Ss||². Remove collisions by inclusion-exclusion on nonconsecutive positions. A single equality of the endpoints costs tr S⁴. The other five single-collision contributions are either zero (a skew cube diagonal times one free score) or score-only (each neighboring backtrack contributes −(n−1)1ᵀS²1). Multiple collisions leave at most three distinct labels. Because entries are signs, their polynomial reduces to a relabeling-invariant constant plus degree-two terms supported on two adjacent edges; this is score-only. To see the last fact, use both signs pointing out of their common center: all centered wedges are in one relabeling orbit, and their total is (||s||²−n(n−1))/2. Hence modulo a function of the scores,
```
L ≡ ||Ss||² − tr S⁴.
```

## Two disjoint paths

Write U_I=Σ_{T⊇I} w(T), with U=U_empty. Inclusion-exclusion for ordered disjoint triples gives
```
2D = U² − Σ_i U_i² + Σ_{i<j} U_ij² − Σ_T w(T)².
U_i = 3(n−1)/2 − s_i²/2 + (Ss)_i,
U_ij = 2 + (S²)_ij − S_ij(s_i−s_j).
```
The first one-site expression splits according to whether i is the path center or an endpoint; the two-site expression sums the third vertex. Both U and Σ_T w(T)² are score-only since cyclic triangle count is determined by scores. Cross terms with (S²)_ij in Σ U_ij² contribute no additional variation: Σ_j S_ij(S²)_ij=0 by the skew cube diagonal, and Σ_{i<j}(S²)_ij is score-only. The remaining matrix-dependent term from the pair squares is tr S⁴/2. Thus tr S⁴ cancels between L and 4D. In the singleton squares use 1ᵀSs=−||s||²; the only surviving terms in the sum are the two stated in the theorem.

This cancellation is specific to the actual Hamilton Walsh sum; the separate fourth trace or either path-shape component need not be constant on a regular slice.

## Independent direct checks

The following replay sums named paths and disjoint wedges directly, without the inclusion-exclusion formulas. On 490 score-preserving legal triangle flips (orders 5–9), all predicted differences agree, including 254 nonzero cases.

```js
const check=()=>{
let p=14;const rand=()=>((p=Math.imul(p,1664525)+1013904223|0)>>>0)/2**32;
function obs(S){
 const n=S.length,s=S.map(r=>r.reduce((a,b)=>a+b,0)),z=S.map(r=>r.reduce((a,b,i)=>a+b*s[i],0));
 let L=0,D=0, T=[];
 for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)for(let k=j+1;k<n;k++)T.push([(1<<i)|(1<<j)|(1<<k),S[i][j]*S[j][k]+S[j][k]*S[k][i]+S[k][i]*S[i][j]]);
 for(let i=0;i<T.length;i++)for(let j=i+1;j<T.length;j++)if(!(T[i][0]&T[j][0]))D+=T[i][1]*T[j][1];
 const go=(v,mask,q,l)=>{if(l===0){L+=q;return}for(let w=0;w<n;w++)if(!(mask>>w&1))go(w,mask|(1<<w),q*S[v][w],l-1)};
 for(let i=0;i<n;i++)go(i,1<<i,1,4);
 return {obs:L+4*D,p:z.reduce((a,v,i)=>a-v*v+2*s[i]*s[i]*v,0)};
}
let checks=0,nz=0,ex;
for(let n=5;n<=9;n++)for(let trial=0;trial<100;trial++){
 const A=Array.from({length:n},()=>Array(n).fill(0));
 for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)A[i][j]=-(A[j][i]=rand()<.5?1:-1);
 const before=obs(A);
 let done=false;
 for(let i=0;i<n&&!done;i++)for(let j=i+1;j<n&&!done;j++)for(let k=j+1;k<n&&!done;k++)if(A[i][j]===A[j][k]&&A[j][k]===A[k][i]){
 for(const [a,b] of [[i,j],[j,k],[k,i]]){A[a][b]*=-1;A[b][a]*=-1}
 const after=obs(A);
 if(after.obs-before.obs!==after.p-before.p)throw Error(JSON.stringify({n,before,after}));
 if(after.obs!==before.obs){nz++;ex??={n,before,after}}
 checks++; done=true;
 }
}
return {checks,nz,ex}
};
console.log(check());
```
