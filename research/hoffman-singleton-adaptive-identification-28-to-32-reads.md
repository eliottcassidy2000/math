# Adaptive identification of an optimal Hoffman–Singleton bank takes 28–32 membership reads

The unknown object is one of the 6,300 **already chosen** optimal remainders. Read a named vertex's membership. This is not the problem of certifying balance of unknown colors, whose optimum is 24. For this identification problem the [fixed-probe optimum](https://github.com/eliottcassidy2000/math/blob/b4aec34b2743c3f6019c0e3f58566f5bcaa829a9/research/hoffman-singleton-optimal-bank-address-fixed-read-and-noise-cost.md) is 49 membership reads. Adaptive identification costs at least **28** and at most **32**. The lower bound is geometric; the upper bound is a verified finite policy.

## The frame forces the lower bound beyond 27

By the [core frame calculation](https://github.com/eliottcassidy2000/math/blob/4b14497b230da9eb890eeac580f4b491b91c7e0b/research/hoffman-singleton-observation-banks-swap-gap-and-equiangular-cores.md), the 252 balanced signed vectors x_U, including both orientations, satisfy Σ x_U x_Uᵗ=600P where P projects onto the −3 eigenspace. With Hoffman–Singleton adjacency A, P=(2I−A)/5+J/50. For three named vertices with e induced edges, expand ∏(1+x_i)/2 and average. The odd moments vanish by complement. The off-diagonal second moment is 1/21 for a nonedge and −9/21 for an edge, so **exactly 36−15e cores contain the triple**. There are no triangles; in particular every triple lies in at least six cores.

Answer yes to the first three distinct reads. There are then at least six candidate cores, each with all 25 hubs possible. Suppose 27 total reads were enough. With 24 left, any next query lying inside any one candidate core U is fatal: answer yes for that core, which leaves all 25 of its hub possibilities, each outside U, and only 23 subsequent membership reads. Distinguishing these possibilities alone needs 24 in the worst case (the equality search for the one hub). Hence the next query would have to be outside *every* candidate core. Answer no, which removes one hub possibility from every core and removes no core. Repeat the same argument with remaining budget and number of hubs both reduced by one. Two distinct cores have at most 15 common outside vertices, so the required string of 24 such queries is impossible. This proves the lower bound 28 even with full adaptivity.

## A certified upper policy

For any surviving bank set compute two elementary lower bounds on further reads: ceiling of log₂ of the count of all banks, and the largest number of possible hubs for a single core minus one. Take the larger. At each decision, try every unused vertex with both possible answers. The replay chooses the score consisting of minus one half of the larger child lower bound, minus 0.15 times the smaller, minus the larger child fraction. Fix the displayed tie order. The exact replay over the indicated bank set has 6,299 internal nodes and depth 32; six bank addresses attain that depth. This is a valid policy, not a claim that the gap 28–32 is closed.

To run, set INPUT to the `all` list from the [omitted-label overlap replay](https://github.com/eliottcassidy2000/math/blob/4b14497b230da9eb890eeac580f4b491b91c7e0b/research/hoffman-singleton-observation-banks-swap-gap-and-equiangular-cores.md), one row per bank (hub, two unused neighbors, omitted label, membership mask as a decimal string). REPORT is an output function.

```js
const bs=Array.from({length:50},(_,i)=>1n<<BigInt(i));const all=INPUT.map(([v,a,b,j,w])=>[v,BigInt(w)]),allIDs=all.map((_,i)=>i);
const cores=[...new Set(all.map(([v,w])=>w^bs[v]))], idc=new Map(cores.map((c,j)=>[c,j]));
const id=all.map(([v,w])=>idc.get(w^bs[v]));let bit=all.map(([v,w])=>bs.map(x=>w&x?1:0));
function LB(Z){let m=0, counts=new Uint8Array(252);for(let i of Z){counts[id[i]]++;if(counts[id[i]]>m)m=counts[id[i]]}return Math.max(m-1,Math.ceil(Math.log2(Z.length)));}
function run(a,order){
let hist={},rootChoice=[],num=0;
function rec(Z,used,d){if(Z.length===1){hist[d]=(hist[d]??0)+1;return d;}
 let max=-1,cr=-1,choice=-1, parts;
 for(const j of order)if(!(used&bs[j])){
  let pr=[[],[]];for(let i of Z)pr[bit[i][j]].push(i);
  if(!pr[0].length||!pr[1].length)continue;
  const lb=pr.map(LB),sc=-Math.max(...lb)*a-Math.min(...lb)*.15-Math.max(pr[0].length,pr[1].length)/Z.length;
  if(sc>max||choice<0){max=sc;choice=j;parts=pr}
 }
 if(choice<0)throw d;if(d<2)rootChoice.push([d,choice,parts.map(z=>z.length)]);
 num++;
 return Math.max(...parts.map(z=>rec(z,used|bs[choice],d+1)));
}
const r=rec(allIDs,0n,0);return {r,hist,rootChoice,num};
}
const r=run(.5,[37,2,46,44,47,11,18,15,26,21,1,48,7,43,3,39,38,19,35,4,13,6,31,8,20,42,34,30,9,49,29,41,5,14,12,28,27,10,23,0,25,45,22,40,17,16,33,32,36,24]);if(r.r>32||r.num!==6299)throw r;REPORT(r);
```

The transfer from [Ferrers guards](https://github.com/eliottcassidy2000/abstract-structures/tree/main/concepts/guarded-ternary-allocation) is a distinction between a named address and the physical reads needed to identify it. The hidden singleton remains costly even after the finite core projection has a neat spectral description.
