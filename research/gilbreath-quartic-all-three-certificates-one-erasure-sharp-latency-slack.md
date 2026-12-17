# One erased intercept costs exactly 195 of fixed-origin accuracy

Keep the 81 maximal quartic alias palettes and the physical intercept b mod 15,015. A reading returns the wheel legality information and the two timing observables: worst cyclic gap, and first stopping index starting at j=1. If one selected intercept can vanish, exact fixed-origin maxima are impossible for a nonempty palette with a unique maximizer. Instead accept an observed maximum no more than Δ below the true maximum, uniformly over all palettes.

**Exact result.** The least achievable slack is **Δ=195**, even allowing the full wheel. At that slack there is one 16-intercept bank for the fixed-origin timing test. It also preserves *exact* cyclic worst gaps, including the empty palette, after one erasure. Add legality against the same erasure and exactly **27** intercepts suffice and are necessary. There are `binom(105,2)^4·104^3` such optimal full-address banks. This is about one erased physical intercept, not a missed physical checkpoint j. All times are modular wheel stops, not assertions about actual primes.

## The two near-maximum witnesses force every address

Use the [fixed-origin root-bank replay](https://github.com/eliottcassidy2000/math/blob/ac4a2f0c3ee73cc0c1f55ddd5e25f9ac516c06e2/research/gilbreath-quartic-alias-fixed-origin-sharp-joint-latency.md) at every full intercept, keeping the first-index table instead of only its maxima. To guarantee error at most Δ even after one erasure, every palette needs two bank entries in its Δ-near-maximum set. A maximizer plus the best different address for singleton +60 are 6,364 and 12,214; their first indices are 11,985 and 11,790, and the former is unique. Thus no Δ<195 can work.

At Δ=195 the eighty nonempty palettes split into eight classes, with near-maximum set exactly one of the following disjoint pairs:
```
4256,11456   4286,11486   4633,14398   4663,14428
6364,12214   6394,12244   6947,11282   6977,11312
```
All sixteen addresses are therefore forced. The empty palette's near-maximum set contains 4,633 and 14,428, so no extra address is needed. The [separate exact cyclic-wait classification](https://github.com/eliottcassidy2000/math/blob/12943cf54f1fd6716a1aae2690823476bcb298d0/research/heraclitus_quartic_alias_temporal_eight_phase_max_law.md) says every nonempty palette inherits the argmax set of its strongest single request; the eight singleton sets suffice for that test. Each of the forced pairs lies inside a different such set, and again 4,633 and 14,428 are exact cyclic witnesses for the empty palette. Thus preserving the other timing read costs nothing.

## Legality on the same addresses

The [erasure quota theorem](https://github.com/eliottcassidy2000/math/blob/da917d2da38444e141aa4de310b3b25a1863e695/research/littlewood-quartic-joint-timing-legality-erasure-budget.md) uses eight disjoint physical owner sets of size 105. Legality survives one erasure iff each has at least two hits; the opposite conflicts follow from those hits. The forced sixteen addresses hit these groups with multiplicities (0,0,0,0,2,1,1,1). The deficit is eleven, giving 27. The four untouched groups each choose two of 105, and the three half-filled groups each choose one of 104, independently. For example one optimum bank in increasing order is
```
86, 88, 92, 94, 146, 148, 152, 281, 283, 287, 289, 4256, 4286, 4633, 4663, 6364, 6394, 6947, 6977, 11282, 11312, 11456, 11486, 12214, 12244, 14398, 14428
```

## Replay

```js
const L=(()=>{

const D=[0,2,6,8,30,32,36,38],N=[60,62,66,68,-30,-28,-24,-22],P=[3,5,7,11,13],W=15015,mod=(a,p)=>(a%p+p)%p;
let marks=[];for(let e=0;e<256;e++)if(((e>>4)&(e&15))===0)marks.push((255^e)|(e<<8));
const roots=new Int32Array(W).fill(-1);
for(let j=1;j<=W;j++){const t=(((j*j)%W)**2+3*j)%W;if(roots[t]<0)roots[t]=j;}
const good=[];
for(let s=0;s<W;s++)if(D.every(d=>P.some(p=>(s+d)%p===0))){
 let I=0;for(let i=0;i<8;i++){
  if(P.slice(0,4).some(p=>(s+D[i])%p===0))I|=1<<i;
  if(P.some(p=>(s+N[i])%p===0))I|=1<<(8+i);
 }
 good.push([s,marks.flatMap((e,k)=>(e&I)===e?[k]:[])]);
}

const profile=new Int32Array(marks.length),where=marks.map(()=>[]),table=marks.map(()=>new Int16Array(W));
for(let b=0;b<W;b++){
 const best=new Int32Array(marks.length).fill(W+1);
 for(const [s,owners] of good){const j=roots[mod(s-b,W)];if(j>0)for(const k of owners)if(j<best[k])best[k]=j;}
 for(let k=0;k<best.length;k++){const v=best[k];table[k][b]=v;if(v>profile[k]){profile[k]=v;where[k]=[];}if(v===profile[k])where[k].push(b);}
}
return {where,marks:marks.map(x=>x>>8),profile:[...profile],table};

})();
const T=(()=>{
const D=[0,2,6,8,30,32,36,38],N=[60,62,66,68,-30,-28,-24,-22],P=[3,5,7,11,13],W=15015;
const mod=(x,p)=>(x%p+p)%p, bit=(s,L,Q)=>L.reduce((m,d,i)=>Q.some(p=>(s+d)%p===0)?m|1<<i:m,0);
const R=Array.from({length:W},()=>[]);
for(let j=0;j<W;j++)R[mod((j*j%W)**2+3*j,W)].push(j);
const S=Array.from({length:W},(_,s)=>s).filter(s=>bit(s,D,P)===255).map(s=>[s,bit(s,D,P.slice(0,4)),bit(s,N,P)]);
const E=Array.from({length:256},(_,e)=>e).filter(e=>!((e>>4)&e));

const groups=Array.from({length:W},(_,b)=>{
 for(const [i,d] of [0,2,6,8].entries()){
  const x=b+d;if(x%15!==4)continue;
  const u=x%13,v=x%11,L=u===3||([3,10].includes(v)&&[0,12].includes(u)),R=u===11||([0,7].includes(v)&&[2,12].includes(u));if(L||R)return i+(R?4:0);
 }return -1;
});
const bestE=[0,1,2,4,8,16,32,64,128];
const banks=bestE.map(e=>{
 const H=S.filter(([s,a,n])=>((a&(255^e))===(255^e)&&(n&e)===e));
 let m=0,B=[];
 for(let b=0;b<W;b++){
  const J=H.flatMap(([s])=>R[mod(s-b,W)]).sort((a,b)=>a-b);let g=0;
  for(let q=0;q<J.length;q++)g=Math.max(g,(J[q+1]??J[0]+W)-J[q]);
  if(g>m){m=g;B=[]}if(g===m)B.push(b);
 }
 return [m,B];
});

return {groups,banks};
})();
const near=L.table.map((vals,k)=>[...vals].flatMap((x,b)=>x>=L.profile[k]-195?[b]:[]));
const two=[...new Set(near.slice(1).map(x=>x.join()))].map(s=>s.split(",").map(Number));
if(two.length!==8||two.some(x=>x.length!==2))throw Error("near sets");
const bank=[...new Set(two.flat())].sort((a,b)=>a-b);
if(bank.length!==16||near[0].filter(b=>bank.includes(b)).length!==2||
   T.banks.some(([_,a])=>a.filter(b=>bank.includes(b)).length!==2)||
   Array.from({length:8},(_,i)=>bank.filter(b=>T.groups[b]===i).length).join()!=="0,0,0,0,2,1,1,1")
 throw Error("three-way bank");
const k=L.marks.indexOf(1), v=[...L.table[k]].sort((a,b)=>b-a);
if(v[0]!==11985||v[1]!==11790)throw Error("195 lower bound");
console.log(bank);
```
