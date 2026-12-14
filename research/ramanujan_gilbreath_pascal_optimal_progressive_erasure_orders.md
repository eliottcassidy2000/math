# Progressive robustness of the 35-lane Gilbreath certificate

[Kaczynski's erasure formula and linear-extension model](https://github.com/eliottcassidy2000/math/blob/263e553d9a70a67610df002477dd92538afe3dfc/research/gilbreath_pascal_saturated_lane_certificates_erasures_and_nested_orders_20261214.md) make it possible to choose a reveal order that is robust *before* all 35 lanes arrive. Here prefix optimality always means among lower ideals of that specific 35-lane witness, at prime 84,047. It does not optimize over different witnesses.

Let I be an ideal and C_u the full binary inverse-zeta column for lane u. The inverse at I is the restriction of C_u to I: for any row in an ideal all predecessors are retained, so the same triangular equations hold there. Hence the worst loss from at most one or two erasures at I is respectively
`L₁(I)=max_u wt(C_u restricted to I)`
and
`L₂(I)=max(L₁(I),max_{u≠v} wt((C_u xor C_v) restricted to I))`,
where u,v run over I. This computes the minimum paid count as |I|−L_t. The nominal certificates on every ideal are saturated. Set a_t(k)=min_{|I|=k} L_t(I). The exact DP sends counts from the empty ideal to larger ideals, adding one lane whenever all predecessors have appeared, retaining only the nodes meeting the requested bounds. An optional shortest path minimizes sum of losses; its lower bound is sum_k a_t(k).

On the 2,502 ideals:
- **One erasure:** 7,680 complete orders attain the sizewise optimum at every prefix, with total loss 364.
- **Two erasures:** 73,096,396,800 complete orders attain the sizewise optimum at every prefix, with total loss 564.
- **Both simultaneously:** the longest path of jointly optimum prefixes stops after 9 reads, even though there are ideals that are jointly optimum at sizes 10, 11 and 12. Thus the first obstruction is genuinely one of nesting, not just two different per-prefix optima. At sizes 13, 14 and 19–23 there is not even a single jointly optimum ideal.
- Every one of the 7,680 one-erasure-optimal orders stays within one paid driver of optimal for two erasures at every size. The reverse policy fails: with exact two-erasure optimality and one unit of slack for the one-erasure criterion, no order gets past 12 reads. So if an observer wants one schedule for both budgets, the one-erasure order is the better compromise on this witness.

This compares erasures among lanes currently read, not adding redundancy to the final witness (the [single-erasure redundancy lower bound](https://github.com/eliottcassidy2000/math/blob/49c7083cbbfe0a097c53aea5acb14fd61ac23645/research/fermat_pascal_optimal_lane_fibers_and_single_erasure_20261214.md) asks a different question). All guarantees retain the free-input model for unread lanes and do not imply a general prime-wall theorem. Append the replay to the code in the linked erasure note; it prints optimal orders as well as counts.

```js

const ideals=[...memo.keys(),full],by=Array.from({length:n+1},()=>[]),cost1=new Map,cost2=new Map,lo1=Array(n+1).fill(Infinity),lo2=lo1.slice();
for(const I of ideals){
 const k=pc(I),D=cols.filter((_,i)=>I&(1n<<BigInt(i))).map(c=>c&I);
 let a=0,b=0;
 for(let i=0;i<D.length;i++){a=Math.max(a,pc(D[i]));for(let j=0;j<i;j++)b=Math.max(b,pc(D[i]^D[j]));}
 b=Math.max(a,b);cost1.set(I,a);cost2.set(I,b);by[k].push(I);lo1[k]=Math.min(lo1[k],a);lo2[k]=Math.min(lo2[k],b);
}
function dp(cost,lo){
 const D=new Map([[0n,[0,0,1n,[]]]]);
 for(let k=1;k<=n;k++)for(let I of by[k]){
  let sum=Infinity,nlo=-1,count=0n,w=null;
  for(let i=0;i<n;i++){const mask=1n<<BigInt(i);if(!(I&mask))continue;
   const prev=D.get(I^mask);if(!prev)continue;
   let s=prev[0]+cost.get(I), a=prev[1]+ +(cost.get(I)===lo[k]);
   if(s<sum||(s===sum&&a>nlo)){sum=s;nlo=a;count=0n;w=[...prev[3],Q[i]];}
   if(s===sum&&a===nlo)count+=prev[2];
  }
  D.set(I,[sum,nlo,count,w]);
 }
 const out=D.get(full);return {sum:out[0],nlo:out[1],count:String(out[2]),order:out[3]};
}
function nested(f){
 let D=new Map([[0n,1n]]);
 for(let k=1;k<=n;k++)for(let I of by[k])if(f(I,k)){
  let z=0n;for(let i=0;i<n;i++)if(I&(1n<<BigInt(i)))z+=D.get(I^(1n<<BigInt(i)))??0n;
  if(z)D.set(I,z);
 }
 return {count:String(D.get(full)??0n),last:Math.max(...[...D.keys()].map(pc))};
}
console.log({lo1,lo2,dp1:dp(cost1,lo1),dp2:dp(cost2,lo2),nest1:nested((I,k)=>cost1.get(I)===lo1[k]),nest2:nested((I,k)=>cost2.get(I)===lo2[k]),joint:nested((I,k)=>cost1.get(I)===lo1[k]&&cost2.get(I)===lo2[k])});


console.log(by.map((I,k)=>[k,I.filter(i=>cost1.get(i)===lo1[k]&&cost2.get(i)===lo2[k]).length]).filter(([k,c])=>!c||k<=12));
console.log(by[10].reduce((m,I)=>{let a=[cost1.get(I),cost2.get(I)].join();m[a]=(m[a]??0)+1;return m},{}));


console.log({slack10:nested((I,k)=>cost1.get(I)<=lo1[k]+1&&cost2.get(I)===lo2[k]),
slack01:nested((I,k)=>cost1.get(I)===lo1[k]&&cost2.get(I)<=lo2[k]+1),
slack11:nested((I,k)=>cost1.get(I)<=lo1[k]+1&&cost2.get(I)<=lo2[k]+1)});

```
