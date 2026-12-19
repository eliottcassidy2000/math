# Eight optimal cap-ten banks with exact span, none with a threshold bit

This completes the cardinality census for [the twelve-read theorem](https://github.com/eliottcassidy2000/math/blob/8f84ad8018f559d4b8f2bfe6f9f7ebff6bac1f0c/research/weil-gilbreath-trusted-span-optimal-twelve-row-reads.md). Fix span 292 and the wheel through primes 3,5,7. Exactly **eight** 12-entry banks recognize the two reference tapes through noiseless third-row reads. The reads common to every optimum are **10,12,31,34,38,42** (zero-based). None of the eight works if the exact span is replaced by the bit “span at least 292”; some larger valid bank is then necessary. This differs from the [59 optima without span](https://github.com/eliottcassidy2000/math/blob/0322201a6ae52af1069fd537860eca3373b99a77/research/heraclitus-gilbreath-all-optimal-fifteen-third-row-banks.md), and from [noisy adaptive repair](https://github.com/eliottcassidy2000/math/blob/697e3fe1f742dca8a8e9eed749e5e9954cd5a3ed/research/cauchy-gilbreath-noisy-span-bit-two-adaptive-checks.md) on the stronger wheel.

```
1,10,12,14,15,16,26,28,31,34,38,42
1,10,12,14,15,16,26,30,31,34,38,42
1,10,12,14,16,19,26,28,31,34,38,42
1,10,12,15,18,23,28,29,31,34,38,42
1,10,12,18,19,23,28,29,31,34,38,42
2,10,12,14,15,16,26,30,31,34,38,42
2,10,12,15,18,23,28,29,31,34,38,42
2,10,12,18,19,23,28,29,31,34,38,42
```

The 21-set certificate from the twelve-read theorem leaves 22,344 candidates. Branch on an unmet set to enumerate all hitting banks of size 12. A memoized four-letter suffix oracle then asks for a wheel-admissible tape differing at any unpinned address. One negative witness eliminates *every* bank missing its mismatch support. Once the 8 exact-span banks are found, repeat the oracle for each with only a lower span bound. It supplies witness spans 296,302,308, with counts 1,3,4 in the order-independent census of the first witness found for each bank. These are witness spans, not a list of all possible rival spans. No single added read extends any of the eight banks to a valid threshold bank (test every added address where its first rival differs). There could still be a threshold bank of size 13 not containing one of these banks; this calculation does not decide that.

The acceptance-path argument for noiseless adaptive queries still applies, so the eight are exactly the possible optimum accepting coordinate sets at exact span. Three different losses stay separate: a named anchor changed, like in [the moving-anchor Pollock tests](https://github.com/eliottcassidy2000/math/blob/eb4a29d538d91a8e4a17be67fb622acd5d608303/research/pollock-octahedral-moving-anchor-sharp-height-fence.md); a syndrome forgotten, like in [the erasure repair budgets](https://github.com/eliottcassidy2000/math/blob/d97b0d5194cbcc6db090e7412e99c22fe0123ddd/research/erdos-gilbreath-seven-erasure-prefix-repair-budgets.md); and an incidence quotient, like in [the positive folded cube](https://github.com/eliottcassidy2000/math/blob/6023b835303497c9d4bdd842bdda25c02b348669/research/riemann-pollock-positive-folded-cube-one-crossing-distance.md). The wheel remains an admissibility test, not a witness on consecutive primes.

```js
const W=[3,3,3,2,1,1,0,0,0,0,1,1,2,1,0,0,0,0,1,0,0,0,0,3,3,3,3,3,3,0,0,3,3,3,3,0,3,3,0,0,0,0,3], E=[[10],[1,2],[8,12],[14,18],[15,19],[16,18],[38,42],[41,42],[27,28,30],[31,37,39],[6,16,23,24],[23,24,25,26],[25,26,29,30],[31,32,35,36],[31,34,38,39],[32,33,34,35,36],[36,37,38,40,41],[6,16,20,24,25,26,27,29],[32,33,34,35,37,38,40,41],[4,9,11,13,14,15,23,25,26,27,28],[3,4,5,11,13,14,16,17,19,25,26,27,28]];
const D=a=>a.slice(1).map((v,i)=>Math.abs(v-a[i])), T=[];
for(let t=0;t<216;t++)T[t]=Array.from({length:6},(_,x)=>D(D(D([t/36|0,(t/6|0)%6,t%6,x])))[0]);
const bit=x=>1n<<BigInt(x), banks=new Set;
function go(F,k,M){
 if(!F.length){if(k)throw Error("smaller");banks.add(M);return;}
 if(!k)return;
 let seen=new Set,lb=0;
 for(const e of F)if(e.every(x=>!seen.has(x))){e.forEach(x=>seen.add(x));lb++;}
 if(lb>k)return;
 const e=F.reduce((a,b)=>b.length<a.length?b:a);
 for(const x of e)go(F.filter(f=>!f.includes(x)),k-1,M|bit(x));
}
go(E,12,0n);
function witness(M,exact){
 const I=W.map((_,i)=>!!(M&bit(i))), dead=Array.from({length:47},()=>new Set);
 const g=[];
 function f(l,s,t,a,b,c,err){
  if(l===46)return err?g.slice():null;
  const key=((((s*216+t)*8+a)*32+b)*128+c)*2+(+err);
  if(dead[l].has(key))return null;
  for(let x=1;x<=5;x++){
   const m=l>=3&&T[t][x]!==W[l-3];if(m&&I[l-3])continue;
   const z=s+2*x,r=45-l;
   if(z+10*r<292||(exact&&z+2*r>292))continue;
   const u=a|1<<(z%3),v=b|1<<(z%5),w=c|1<<(z%7);
   if(u===7||v===31||w===127)continue;
   g.push(x);const q=f(l+1,z,(t*6+x)%216,u,v,w,err||m);g.pop();
   if(q)return q;
  }
  dead[l].add(key);return null;
 }
 return f(0,0,0,1,1,1,false);
}
const pool=[], good=[], spans={};
const sup=g=>D(D(D(g))).reduce((m,x,i)=>x===W[i]?m:m|bit(i),0n);
for(const M of banks){
 if(pool.some(x=>(x&M)===0n))continue;
 const w=witness(M,true);if(w){pool.push(sup(w));continue;}
 good.push(W.flatMap((_,i)=>M&bit(i)?[i]:[]));
 const r=witness(M,false);if(!r)throw Error("threshold");
 const t=r.reduce((s,x)=>s+2*x,0);spans[t]=(spans[t]??0)+1;
 const H=sup(r);
 for(let i=0;i<W.length;i++)if(H&bit(i))
   if(!witness(M|bit(i),false))throw Error("extension");
}
if(banks.size!==22344||good.length!==8||JSON.stringify(spans)!=='{"296":1,"302":3,"308":4}')
 throw Error("census");
console.log(good);
```
