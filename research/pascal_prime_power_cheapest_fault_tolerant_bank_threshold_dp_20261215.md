# Cheapest fault-tolerant Pascal banks over every prime field

[Lagrange's cheapest basis](https://github.com/eliottcassidy2000/math/blob/e10d4d56a14557694728d00bd117aafcb5e7ca6d/research/pascal_prime_power_cheapest_named_basis_and_exact_mask_count.md) prices a bank that merely reconstructs, and [Nemenyi's weighted binary design](https://github.com/eliottcassidy2000/math/blob/f5aebce7ff6a9909b7ef41f1230a1f6b0a4df6ee/research/nemenyi_gilbreath_cheapest_fault_tolerant_pascal_tie_bank_20261215.md) prices error protection for p=2. The [odd-prime distance recurrence](https://github.com/eliottcassidy2000/math/blob/98227f0aa42c78438a33a6464a868dc3f3ad2300/research/pascal_prefix_codes_odd_prime_weighted_distance_and_min_sum_20261215.md) gives a common extension: optimize additive prices for a prescribed distance Δ on any prime-power board, with separately available, possibly repeated, reports in each slot.

## Two local quotas, one scalar threshold

Write r=qH+s on a board of pH depths. For each low-digit fiber, let w_i be the counts chosen at its p high digits. For 0<q<p put k=p−q. Define S_j as the sum of the j smallest w_i. The lower polynomial part requires **S_(k+1)≥Δ in every fiber**. The higher part sends one effective count S_k per fiber to the smaller width-s problem. Given a required effective count b, it is therefore necessary and sufficient locally to buy the cheapest counts with
```
S_k ≥ b,     S_(k+1) ≥ Δ.
```
For q=0 the only test is the quota b on the sum of all counts; for q=p take at least Δ at every original coordinate, and there is no remainder. Zero remainder s=0 means only the lower-part obligations.

Define C_i(t) as the price of the t cheapest available copies at site i, or infinity if impossible. All counts can be capped at Δ without changing feasibility: any word that hits a clipped site already has weight at least Δ. To solve the local problem enumerate z=w_(k+1) from 0 to Δ. There are k distinguished counts at most z. All remaining counts can be lowered to z, because costs are nonnegative and because neither order statistic changes. If the k distinguished counts sum to h, the two inequalities reduce to **h≥max(b,Δ−z)**. At each site the dynamic program can pay C_i(z) outside the k and any C_i(t), 0≤t≤z, inside; the states track the number chosen inside and their sum truncated at Δ. At termination use the optimum for k distinguished sites and sufficient sum. A suffix minimum tabulates every requested b from the same state array for that z.

This gives one nondecreasing local cost curve indexed by effective quota b. Take its b=0 price as a mandatory baseline and pass only the incremental price curve to the next level. Add the baseline back after recursion. Subtracting baselines is important: every fiber's lower constraint is required even if its effective coordinate is unused by the smaller code. The construction is exact in both directions. Any good bank induces feasible local quotas and a good reduced bank; in the other direction, implementing recursively chosen quotas can only increase the effective multiplicities, so it preserves distance. Saving the local choices gives a literal purchased sub-bank. The displayed implementation computes price only.

Work is O(W p Δ³) arithmetic operations after collecting leaf prices (order p·k·Δ² per threshold and fiber, and geometrically decreasing board sizes). Dependence on Δ is deliberately numerical; the rule is independent of price magnitudes. At p=2 the sorted sums are the pair minimum and sum, so Nemenyi's efficient pair recurrence can be used instead. At Δ=1 it reduces to a cheapest basis as in Lagrange: q distinct sites become mandatory, then one more may be purchased in that fiber.

## Unit-priced unlimited local copies

When all copies in one fiber cost one and 0<q<p, the exact local optimum has
```
z* = max(ceil(b/k), ceil(Δ/(k+1))),
price = (p−k) z* + max(b,Δ−z*).
```
For fixed z the smallest allowed sum is max(b,Δ−z) and it can be split into k integers in [0,z] exactly when it is ≤kz. The stated z* is the smallest feasible threshold. The objective is the maximum of two nondecreasing affine functions of z, hence is minimal there. For example in a ternary 9-site board, width 5 and target distance 2, at least two reports are mandatory in each of the three high-digit fibers. Two distinct sites per fiber attain the bound: their reduced counts are all one and the shorter width-2 ternary code has distance 2. Thus six reports are necessary and sufficient in this uniform example.

Only the p=2 Pascal code comes from reducing the signed integer Gilbreath tie equations. The arbitrary-prime result is for the named Pascal carrier. It neither finds missing prime ties nor improves the next-wall bound. Exact replay against every possible purchase in 504 priced small banks:
```js
function minCost(C,p,r,D){
 if(!r||!D)return 0;
 const W=C.length;
 if(W===1)return C[0][D]??Infinity;
 const H=W/p,q=Math.floor(r/H),s=r-q*H, read=(a,j)=>a[j]??Infinity;
 if(q===p)return C.reduce((a,b)=>a+read(b,D),0);
 const A=[];
 for(let u=0;u<H;u++){
  const xs=Array.from({length:p},(_,v)=>C[u+H*v]);
  const best=Array(D+1).fill(Infinity);
  if(!q){
   let F=Array(D+1).fill(Infinity);F[0]=0;
   for(const C of xs){
    let G=Array(D+1).fill(Infinity);
    for(let h=0;h<=D;h++)for(let x=0;x<=D;x++){const t=Math.min(D,h+x);G[t]=Math.min(G[t],F[h]+read(C,x));}
    F=G;
   }
   for(let t=D;t>=0;t--)best[t]=Math.min(F[t],best[t+1]??Infinity);
  }else{
   const k=p-q, tab=()=>Array.from({length:k+1},()=>Array(D+1).fill(Infinity));
   for(let z=0;z<=D;z++){
    let F=tab();F[0][0]=0;
    for(const C of xs){
     const G=tab();
     for(let j=0;j<=k;j++)for(let h=0;h<=D;h++){
      G[j][h]=Math.min(G[j][h],F[j][h]+read(C,z));
      if(j<k)for(let x=0;x<=z;x++){const t=Math.min(D,h+x);G[j+1][t]=Math.min(G[j+1][t],F[j][h]+read(C,x));}
     }
     F=G;
    }
    for(let h=D-1;h>=0;h--)F[k][h]=Math.min(F[k][h],F[k][h+1]);
    for(let t=0;t<=D;t++)best[t]=Math.min(best[t],F[k][Math.max(t,D-z)]);
   }
  }
  A.push(best);
 }
 if(!s)return A.reduce((a,b)=>a+b[0],0);
 // Every block has its own base obligation, even if no increment is used below.
 if(A.some(a=>!Number.isFinite(a[0])))return Infinity;
 const base=A.reduce((x,y)=>x+y[0],0);
 return base+minCost(A.map(a=>a.map(x=>x-a[0])),p,s,D);
}
function dist(w,p,r){
 if(!r)return Infinity;if(w.length===1)return w[0];
 const H=w.length/p,q=Math.floor(r/H),s=r-q*H,b=[];
 let a=Infinity;
 for(let u=0;u<H;u++){
  const x=Array.from({length:p},(_,v)=>w[u+v*H]).sort((a,b)=>a-b);
  const y=x.slice(0,p-q).reduce((a,b)=>a+b,0);b.push(y);if(q)a=Math.min(a,y+x[p-q]);
 }
 return Math.min(a,dist(b,p,s));
}
let st=2983192;const g=()=>st=(Math.imul(st,1664525)+1013904223)>>>0;
let n=0;
for(const [p,W] of [[2,2],[2,4],[2,8],[3,3],[3,9],[5,5],[7,7]]){
 for(let trial=0;trial<72;trial++){
  const D=1+g()%5,r=1+g()%W,C=Array.from({length:W},()=>{
   const k=g()%3,A=[0];for(let i=0;i<k;i++)A.push(A.at(-1)+g()%8);return A;
  });let best=Infinity,a=[];
  function brute(i,v){
   if(v>=best)return;
   if(i===W){if(dist(a,p,r)>=D)best=v;return;}
   C[i].forEach((cost,x)=>{a[i]=x;brute(i+1,v+cost);});
  }
  brute(0,0);
  if(minCost(C,p,r,D)!==best)throw Error("mismatch brute");
  n++;
 }
}
console.log(n);
```
