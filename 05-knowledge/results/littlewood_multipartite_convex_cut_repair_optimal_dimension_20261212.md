# Convex rank-cut repair costs linear, not quadratic, total displacement

December 12, 2026. The [convex prefix repair](https://github.com/eliottcassidy2000/math/blob/a19113a87ab99116ee135ad73418d5b0eefd6234/05-knowledge/results/hadamard_multipartite_noisy_cuts_convex_repair_20261212.md) admits a better dimension estimate in the whole-list norm. For sorted k-lists a,b in [0,1], if all marked prefix sums, including total, differ by at most η, there is a sorted repaired list z in [0,1] with exactly a's marks and

```
sum |z_i−b_i| ≤ 16kη .
```

Linear growth in k is necessary even with total exact and just two proper marks. For the sup norm the [known (2k+2)η bound](https://github.com/eliottcassidy2000/math/commit/66a233f86e72cdb438bc8a7af8e8cd99957b43b5) is tight up to its additive constant in the factor: the example below forces (2k−5)η.

## Charge the envelope gap by gap

Write A,B for the convex prefix interpolants. Use the existing construction C=max(B−η, ℓ_j over marked j). Each ℓ_j is a supporting line of the convex marked-target interpolant at j; relative to a supporting line of B there, its height changes by at most η and its slope by at most 2η. It follows that C meets all required marks and the increments z_i remain in [0,1] and sorted.

On a gap [j,j′] of length L between successive marks, all lines from the left of j are dominated there by ℓ_j, because their slopes are at most the slope of ℓ_j and their heights at j are no greater. The analogous comparison to ℓ_j′ holds for lines from the right. Thus
```
C−B = max(−η, ℓ_j−B, ℓ_j′−B)  on this gap.
```
Each ℓ−B is concave. Clipping it below at −η gives a unimodal function: it can climb and fall once, so its total variation is at most twice its range. Each upper value is at most η+2Lη, by comparison with its own old supporting line of B at the endpoint. The total variation of each clipped function is therefore at most 4(L+1)η. The variation of their maximum is at most the sum of the variations (check on any finite partition). Hence C−B has variation at most 8(L+1)η on this gap. Sum over gaps: their lengths sum to k, and their number is at most k. The integer-rank differences of C−B have absolute sum at most that total variation.

In particular the moment perturbation incurred by repairing all marks is at most 16mkη at power m, by the elementary power Lipschitz bound on [0,1], rather than the quadratic-in-k repair estimate.

## A two-cut obstruction

For k≥3 set c=1/[2(k−1)] and take 0<η≤1/(16k). Start with
```
b = (c repeated k−1 times, 1/2).
a = (c−η, c+2η repeated k−2 times, 1/2−(2k−5)η).
```
Both lists are positive sorted with total 1. Mark ranks 1 and 2. Their prefix errors are −η and +η, respectively. Any valid z must have z₁=c−η and z₂=c+2η; sortedness forces z_i≥c+2η at every i=2,...,k−1. The last coordinate therefore drops by at least (2k−5)η. Since total is conserved, the full displacement is twice the sum of upward changes, at least 4(k−2)η. The displayed a attains both lower bounds for this instance.

## Exact replay

The code checks 20317 finite envelope repairs and 118 scaled lower-bound instances. Scale 60 clears all secant denominators through k=6. The proofs above are independent of the checks.

```js
function verify(){
let pairs=0,lower=0;
function lists(k,min=0,p=[]){
 if(!k)return[p];
 return Array.from({length:4-min},(_,i)=>i+min).flatMap(x=>lists(k-1,x,[...p,x]));
}
const sum=p=>p.reduce((a,x)=>a+x,0);
const prefix=p=>p.reduce((a,x)=>(a.push(a.at(-1)+x),a),[0]);
for(let k=3;k<=6;k++){
 const L=lists(k),D=60;
 for(const a of L)for(const b of L){
  if(sum(a)!==sum(b))continue;
  const A=prefix(a), B=prefix(b);
  for(let mask=1;mask<1<<(k-1);mask++){
   const U=[0,...Array.from({length:k-1},(_,i)=>i+1).filter(j=>mask&(1<<(j-1))),k];
   const eta=Math.max(...U.map(j=>Math.abs(A[j]-B[j])));
   const g=U.map((j,l)=>{
    const lo=l===0?0:D*(A[j]-A[U[l-1]])/(j-U[l-1]);
    const hi=l+1===U.length?3*D:D*(A[U[l+1]]-A[j])/(U[l+1]-j);
    return Math.min(hi,Math.max(lo,D*b[Math.max(0,j-1)]));
   });
   const C=A.map((_,i)=>Math.max(D*(B[i]-eta),...U.map((j,l)=>D*A[j]+g[l]*(i-j))));
   const z=b.map((_,i)=>C[i+1]-C[i]);
   if(U.some(j=>C[j]!==D*A[j])||z.some((x,i)=>x<0||x>3*D||(i&&x<z[i-1]))||
      sum(z.map((x,i)=>Math.abs(x-D*b[i])))>16*k*D*eta)throw Error([a,b,U,z]);
   pairs++;
  }
 }
}
for(let k=3;k<=120;k++){
 const D=16*k*(k-1),c=8*k,eta=k-1;
 const b=[...Array(k-1).fill(c),D/2],a=[c-eta,...Array(k-2).fill(c+2*eta),D/2-(2*k-5)*eta];
 if(sum(a)!==sum(b)||a.some((x,i)=>x<=0||(i&&x<a[i-1]))||
    sum(a.map((x,i)=>Math.abs(x-b[i])))!==4*(k-2)*eta)throw Error(k);
 lower++;
}
return {pairs,lower};
}
console.log(verify());
```
