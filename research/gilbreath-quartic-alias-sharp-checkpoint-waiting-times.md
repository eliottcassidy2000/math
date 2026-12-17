# Exact waiting times for the 81 maximal quartic alias settings

The [four-conflict joint switch](https://github.com/eliottcassidy2000/math/blob/deb4b6d11e381fd53c96c1d680450f42717969fa/research/gilbreath-quartic-eight-core-four-conflict-alias-switch.md) shows that every intercept has a common kill somewhere for 81 maximal settings. The wait varies sharply even when the number of new requests stays fixed.

At a fixed setting, we maximize over all intercepts and all starting checkpoints. Here is the exact distribution of the longest runs **without** a simultaneous kill:

| Longest live run | Number of maximal settings |
| ---: | ---: |
| 1154 | 1 |
| 7006 | 2 |
| 10009 | 6 |
| 12011 | 18 |
| 15014 | 54 |

In particular all 16 full four-request settings reach 15014, the maximum possible for this wheel. Each has an intercept with exactly one kill in the entire period. The unmodified eight-core with all owners duplicated needs at most 1154 live checkpoints, not 15014. One requested offset already suffices to reach the full wait: requesting 66 or −24 does it. A single request of 62 or −28 instead gives 7006. This is for the wheel and these aliases, not a statement about actual prime runs.

## Model and an address distinction

Let W=15015=3·5·7·11·13, f(j)=j⁴+3j and shifts s=f(j)+b mod W. A simultaneous kill is a shift at which every offset in the chosen palette is divisible after adding s by some wheel prime. For a maximal setting, let e encode requests in the order 60,62,66,68,−30,−28,−24,−22. The mask of duplicated owners is precisely 255 XOR e. A shift covers an aliased owner precisely when one of 3,5,7,11 covers that owner, since its several offsets coincide at those primes and have distinct mod-13 digits. The answer does not depend on which distinct digits were used.

Precompute the two masks for each eligible shift, as in the joint switch proof. Then for each b, scan j in order and take consecutive gaps cyclically between shifts carrying the required masks. The largest gap minus one is the exact live-run ceiling, including runs that wrap through zero. Every check is modular. The fourth power is computed by squaring a reduced square, to keep every integer exact in JavaScript.

The earlier existence calculation could drop the intercept mod 7: f permutes mod 7. A waiting-time calculation must retain it. Changing the intercept at that prime permutes kill addresses and need not preserve their order. We scan all 15015 phases here. For example, with only 66 requested, b=58 gives a unique kill at j=14592 mod W. With only 62 requested, b=62 gives consecutive kills at j=578 and 7585.

## Replay (JavaScript)

```js
const run=()=>{
const P=[3,5,7,11,13],W=15015,D=[0,2,6,8,30,32,36,38],N=D.map((a,i)=>a+(i<4?60:-60));
const mod=(x,p)=>(x%p+p)%p, f=j=> ((j*j)%W)**2+3*j;
const vals=Array.from({length:W},(_,j)=> (f(j)%W));
const ok=new Int32Array(W).fill(-1);
let good=0;
for(let s=0;s<W;s++)if(D.every(d=>P.some(p=>(s+d)%p===0))){
 let a=0,b=0; for(let i=0;i<8;i++) { if(P.slice(0,4).some(p=>(s+D[i])%p===0))a|=1<<i;if(P.some(p=>(s+N[i])%p===0))b|=1<<i; } ok[s]=a|(b<<8);good++;
}
const masks=Array.from({length:256},(_,i)=>i).filter(e=>!(e&(e>>4)&15));
const res=masks.map(e=>({e,k:e.toString(2).replace(/0/g,'').length,max:0,phase:null,at:null,minHits:W}));
for(let b=0;b<W;b++){
 const first=new Int32Array(81).fill(-1),last=new Int32Array(81).fill(-1);
 const h=new Int32Array(81);
 for(let j=0;j<W;j++){
   const pp=ok[(vals[j]+b)%W]; if(pp<0)continue;
   for(let z=0;z<81;z++){const e=masks[z], required=(255^e)|(e<<8); if ((pp&required)!==required)continue;
     h[z]++;
     if(first[z]<0)first[z]=j;
     else if(j-last[z]>res[z].max) Object.assign(res[z],{max:j-last[z],phase:b,at:last[z]});
     last[z]=j;
   }
 }
 for(let z=0;z<81;z++){
   if(first[z]<0)throw Error("missing");
   const gap=first[z]+W-last[z]; const r=res[z];
   if(gap>r.max)Object.assign(r,{max:gap,phase:b,at:last[z]});
   r.minHits=Math.min(r.minHits,h[z]);
 }
}
return {res,good};

};
const {res,good}=run();
const target={1155:1,7007:2,10010:6,12012:18,15015:54};
const freq={};for(const r of res)freq[r.max]=(freq[r.max]??0)+1;
if(good!==224 || JSON.stringify(freq)!==JSON.stringify(target))throw Error("distribution");
if(res.filter(r=>r.k===4).length!==16 ||
   !res.filter(r=>r.k===4).every(r=>r.max===15015&&r.minHits===1))throw Error("full requests");
const witnesses=[{"e":0,"k":0,"max":1155,"phase":13,"at":1152,"minHits":13},{"e":1,"k":1,"max":12012,"phase":64,"at":5583,"minHits":2},{"e":2,"k":1,"max":7007,"phase":62,"at":578,"minHits":4},{"e":4,"k":1,"max":15015,"phase":58,"at":14592,"minHits":1},{"e":8,"k":1,"max":10010,"phase":56,"at":9587,"minHits":2},{"e":15,"k":4,"max":15015,"phase":58,"at":14592,"minHits":1}];
for(const r of witnesses)if(JSON.stringify(res.find(s=>s.e===r.e))!==JSON.stringify(r))throw Error("witness");
```
