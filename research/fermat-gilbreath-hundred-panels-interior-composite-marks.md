# Six divisor receipts when the sites are known to lie inside prime gaps

This is an exact certificate for the ten unresolved panels of [Weil's published hundred-panel census](https://github.com/eliottcassidy2000/math/blob/0354be047fd1660b81d7229950d938bd9e826e7b/research/weil-gilbreath-hundred-panels-one-erased-physical-anchor.md), in a **different observation model**. It does not improve the nine-prime-site optimum in that model, or settle Gilbreath, or assume a uniform supply of useful future gaps.

## Two different pieces of information

A site is named by a prime index i and positive even offset d. Its absolute value x=S_i+d is a display label, **not** given to the decoder. We use only sites in actual prime gaps, 0<d<S_(i+1)-S_i. Write a rival tape as r+C_j. A reported odd prime factor q of the marked site imposes r=-C_i-d mod q. Reject the rival if any marked prime C_j+r vanishes mod q, or if two requirements on the same q disagree. This is exact feasibility for the remaining *local model*: each candidate passed the unanchored admissibility wheel; different q combine by CRT, and the model requires the prime sites to be units. It makes no claim that a surviving translate is prime.

If the report additionally certifies that the offset lies strictly inside this named gap, reject also when C_(i+1)-C_i≤d. This is a lower bound, not an exact gap. The two observations are logically distinct: a divisor alone is just a phase read at the left prime, while the strict-position mark supplies actual adjacency information. The site bank is optimized *after seeing the finite transcript*, as in the earlier study. In the divisor-only model nomination itself is not treated as giving the strict-position mark. Only positive divisibility receipts are charged; this is not an adaptive bit complexity or cost of obtaining the position marks.

## Exact finite optima

The eight isolated supports each need at least one interior site and share none with the other panels. For the overlapping panels ending at 435817 and 435859, no single site works even with all its positive prime factors and the strict-position mark. Exactly three physical pairs suffice with all their factors, with or without the mark: (435591,435705), (435643,435689), (435643,435693). At two sites, both models require at least four positive prime-factor receipts, with least possible largest factor 47 at that cost. One witness checks q=31,47 at 435643 and q=19,23 at 435689. For each panel the same physical site is addressed with its *own index* of the left prime.

Thus the global site optimum is **10**. At that optimum:

| Model | Minimum positive factor receipts | Least largest factor at both optima |
|---|---:|---:|
| Relative positions and zero divisibility receipts only | 12 | 59 |
| Also certify strict interior position | 6 | 47 |

With the position mark, the six isolated panels ending at 185797, 361213, 407401, 1053617, 1240559 and 1302017 need no factors; their respective sites are 185547, 360799, 407373, 1053613, 1240267 and 1301953. The other two isolated panels need one receipt each, q=3 at 790275 and 1446705. Position alone does not settle the overlap even with both sites. The point is not that more CRT primes solve adjacency: a single *named lower bound* can do the work of a factor in six disjoint supports.

## Replay

Use the pinned source above from its JavaScript block opening through the definition of G, and end its IIFE immediately afterwards with `return G;})();`. To this point the code builds the actual consecutive-prime inputs with a sieve through 2,000,000, and enumerates every opposite-apex coarse/parity tape that passes its unanchored wheel. Then append `const G=result100;` and the code below. Verify the G census (ending primes and survivor counts) against the pinned source. For each support we list *every* interior odd site, factor by trial division, and do not prefilter out a site whose individual residue tests are all ineffective: such a site might still help when a repeated q gives incompatible phase requirements. For the overlap, monotonicity allows checking a pair with all factors before checking all subsets.

```js
const O=G.map(g=>{
 const a=[];
 for(let i=0;i+1<g.S.length;i++)for(let x=g.S[i]+2;x<g.S[i+1];x+=2){
  let n=x; const fs=[];
  for(let q=3;q*q<=n;q+=2)if(n%q===0){fs.push(q);while(n%q===0)n/=q;}
  if(n>1)fs.push(n);
  if(fs.includes(x))throw Error("not an interior composite");
  a.push({x,i,fs});
 }
 return a;
});

function run(G,O,usePos){
const P=G.slice(3,5),map=new Map();
for(let a=0;a<2;a++)for(const o of O[a+3]){const s=map.get(o.x)??{x:o.x,fs:o.fs,i:[-1,-1]};s.i[a]=o.i;map.set(o.x,s);}
const A=[...map.values()];
const report=(s,qs)=>({s,qs});
const accepts=(g,c,a,Z)=>{
 const b=new Map();
 for(const {s,qs} of Z){const i=s.i[a]; if(i<0)continue;
 if(usePos && c[i+1]-c[i]<=s.x-g.S[i])return false;
 for(const q of qs){const r=g.S[i]-c[i];
 if(b.has(q)&&(b.get(q)-r)%q===0)continue;
 if(b.has(q)||c.some(v=>(r+v)%q===0))return false;b.set(q,r);}
 }return true;
};
const ok=Z=>P.every((g,a)=>g.C.every(c=>!accepts(g,c,a,Z)));
const single=A.filter(s=>ok([report(s,s.fs)]));
const pairs=[],opts=[];
for(let i=0;i<A.length;i++)for(let j=i+1;j<A.length;j++){
 const s=A[i], t=A[j]; if(!ok([report(s,s.fs),report(t,t.fs)]))continue;
 pairs.push([s.x,t.x]);
 for(let x=0;x<1<<s.fs.length;x++)for(let y=0;y<1<<t.fs.length;y++){
 const u=s.fs.filter((q,k)=>x>>k&1),v=t.fs.filter((q,k)=>y>>k&1);
 if(!usePos&&(!u.length||!v.length))continue;
 if(ok([report(s,u),report(t,v)]))opts.push({xs:[s.x,t.x],f:[u,v],cost:u.length+v.length,max:Math.max(0,...u,...v)});
 }
}
opts.sort((a,b)=>a.cost-b.cost||a.max-b.max);
const isolated=G.map((g,a)=>O[a].flatMap(o=>{
 const s={...o,i:[o.i]}; const at=qs=>g.C.every(c=>!accepts(g,c,0,[report(s,qs)]));
 if(usePos&&at([]))return [[0,0,o.x]];
 return o.fs.filter(q=>at([q])).map(q=>[1,q,o.x]);
}).sort((a,b)=>a[0]-b[0]||a[1]-b[1]||a[2]-b[2])[0]??null);
return {single:single.map(s=>s.x),pairs:pairs.length,firstPairs:pairs.slice(0,4),best:opts[0],isolated};
}

const X=[run(G,O,false),run(G,O,true)];
for(const r of X){
 if(r.single.length||r.pairs!==3||r.best.cost!==4||r.best.max!==47)throw Error("pair optimum");
}
const expect=[[12,59],[6,47]];
for(let j=0;j<2;j++){
 const r=X[j], d=r.isolated.filter(Boolean);
 if(d.length!==8||d.reduce((a,t)=>a+t[0],r.best.cost)!==expect[j][0]
  ||Math.max(r.best.max,...d.map(t=>t[1]))!==expect[j][1])throw Error("global optimum");
}
console.log(JSON.stringify(X,null,2));
```

The next test is whether analogous *indexed gap lower bounds* recur often enough on actual long prime windows to give a renewal argument. A finite table of positive receipts, even if locally conclusive, does not provide that implication.
