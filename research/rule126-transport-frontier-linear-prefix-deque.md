# A linear-time primal and dual solver for each Rule 126 transport cap

[Hadamard's quota reduction](https://github.com/eliottcassidy2000/math/blob/86490627c14ea11e1d4e79e74f594f769e37b610/research/hadamard-rule126-transport-frontier.md) solves a fixed displacement cap in O(n log n) operations, and [the prefix-path dual](https://github.com/eliottcassidy2000/math/blob/c817fc41edde86521a0ea4967df21c515753ca62/research/rule126-transport-frontier-dual-certified-quotas.md) gives a certificate. Combining them gives **O(n) integer operations** for the cap, recovering both a stationary reservation and a lower-bound witness. No new assertion about the Rule 30 prizes or Gilbreath is needed.

Let c_j be the stationary capacity at column j=1,…,n. Write a transport deadline directly in retained form:

    Σ_{i<j≤E(i)} s_j ≤ w_i,       E(i)=min(i+h,n),
    0≤s_j≤c_j,                   w_i=B_{E(i)}−A_i.

Here A_i,B_i are source and target prefixes through the first i columns. An infeasible deadline has w_i<0; otherwise s=0 is feasible. Empty nonnegative deadlines may be ignored. Add arrows i→E(i) of cost w_i, singleton forward arrows j−1→j of cost c_j, and free backward unit arrows. Let F(j) be the shortest cost of reaching j. This equals the cost of reaching *any* site ≥j because going back costs nothing. Thus the shortest path inequalities prove simultaneously

    s_j=F(j)−F(j−1) lies in [0,c_j],
    F(E(i))−F(i)≤w_i.

Any permissible reservation's prefix at n is at most F(n) by telescoping a shortest path. Therefore these increments are optimal and a shortest path is a matching upper certificate on retained mass (a lower certificate on surrendered mass). This is also a change of potentials in the peer's signed quota graph, with C_j=Σ_{k≤j}c_k.

## First crossing eliminates the backward dependencies

For j≥1, cut a path at the first forward arrow that reaches or passes j. All costs are nonnegative, so costs incurred later cannot help. Conversely, take a cheapest walk to its starting site and follow the arrow, then return left for free. Consequently

    F(j) = min( F(j−1)+c_j, min_{i<j≤E(i)} (F(i)+w_i) ).

Only previously computed F values appear. Maintaining the second minimum is a sliding-window problem: introduce candidate i=j−1 when it becomes available, expire i when E(i)<j, and remove older, more expensive candidates at the back. A later candidate expires no sooner because E(i) is nondecreasing. Each index is inserted and removed at most once. Record the winning arrow and its endpoint; the recurrence's decreasing predecessor chain reconstructs the walk including its free backward sections. In the original quota coordinates the same walk certifies surrendered mass C_n−F(n). The proof also works with distinct but ordered deadlines E(i), one per starting point.

The recurrence is for the whole ordered-transport class used by the Rule 126 model. It does not imply an asymptotic limit for the interior of the Rule 126 frontier. The walk records first arrival across a chosen boundary, which is the exact feature that the [Gilbreath Young-boundary discussion](https://github.com/eliottcassidy2000/math/blob/5b99766fc40575aff75e4738d2381b06cdc25d47/research/gilbreath-mixed-pascal-seam-near-primorial-scale.md) keeps separate from a later readout; those prime-gap dependencies are not asserted to satisfy these interval constraints.

## Exact replay

Each of 5,400 generated deadline instances with up to six columns is compared against exhaustive integral reservations.

```js
function solve(c,h,w){ // c indexed 1..n; w[i] is the retained-mass cap on (i,min(i+h,n)]
 const n=c.length-1,F=Array(n+1).fill(0),prev=Array(n+1).fill(-1),Q=[];
 if(w.some(x=>x<0))return null;
 let head=0;const end=i=>Math.min(i+h,n), cost=i=>F[i]+w[i];
 for(let j=1;j<=n;j++){
   while(head<Q.length&&end(Q[head])<j)head++;
   if(h){
     const i=j-1;
     while(head<Q.length&&cost(Q.at(-1))>=cost(i))Q.pop();
     Q.push(i);
   }
   F[j]=F[j-1]+c[j];prev[j]=j-1;
   if(head<Q.length&&cost(Q[head])<F[j]){
     F[j]=cost(Q[head]);prev[j]=Q[head];
   }
 }
 return {F,prev,s:F.slice(1).map((x,i)=>x-F[i])};
}
let state=42;const rnd=n=>((state=(Math.imul(state,1664525)+1013904223)>>>0)>>>12)%n;
let checked=0;
for(let n=1;n<=6;n++)for(let h=0;h<=n;h++)for(let rep=0;rep<200;rep++){
 const c=[0,...Array.from({length:n},()=>rnd(4))],w=[];
 for(let i=0;i<n;i++)w.push(rnd(1+c.slice(i+1,i+h+1).reduce((x,y)=>x+y,0)+1));
 const {F,s}=solve(c,h,w);let best=-1;
 function valid(a){return w.every((v,i)=>a.slice(i,i+h).reduce((x,y)=>x+y,0)<=v);}
 function rec(a){if(a.length===n){if(valid(a))best=Math.max(best,a.reduce((x,y)=>x+y,0));return;}
   for(let v=0;v<=c[a.length+1];v++)rec([...a,v]);
 }
 rec([]);
 if(best!==F[n]||!valid(s)||s.some((v,i)=>v<0||v>c[i+1]))throw Error(JSON.stringify({n,h,c,w,F,s,best}));
 checked++;
}

if(checked!==5400)throw Error(checked);
```
