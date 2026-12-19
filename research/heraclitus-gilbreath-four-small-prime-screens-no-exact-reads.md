# Four small-prime screens suffice for the zero-exact-read Gilbreath panel

2026-12-19. Replace the mod-three-only conditions in the [finite zero-exact-read certificate](https://github.com/eliottcassidy2000/math/blob/d55c491c823f05ed25d8211ba57b276400384519/research/heraclitus-gilbreath-zero-exact-reads-mod-three-phase.md) by the ordinary wheel for **3, 5, 7**, applied only at cuts **1, 3, 4, 5** (a cut counts appended half-gaps from the starting mark 3). Ignore divisibility at every other cut. A cumulative mark at a screened cut must not be divisible by a wheel prime, except if it equals that prime itself. The observer uses no exact additional anchor or gap. Positivity, source cap 36, and measured mod-8 colors through row 64 are still supplied. The panel has 8,192 half-gaps and does not settle the full conjecture.

## Two separate minima in the restricted prefix model

The right-diagonal witness filter through cut 217 excludes all bad early-wall histories with these four specified tests. Binary reset at depth 64 already follows from the supplied colors and caps alone by the [independent no-wheel pass](https://github.com/eliottcassidy2000/math/blob/d55c491c823f05ed25d8211ba57b276400384519/research/heraclitus-gilbreath-zero-exact-reads-mod-three-phase.md).

- Allowing screens anywhere **among the first five cuts**, the unique minimum is four, specifically {1,3,4,5}. The replay checks all 31 banks of size at most four.
- If the {3,5,7} wheel is applied at **every** cut up to a horizon, the earliest sufficient horizon is cut five. Screening through cut four leaves 420 bad final states at cut 217. They are states, not a count of distinct tapes.
- For a smaller wheel {3,5}, the full-prefix horizon is nine. For {3} alone it is 217. These are exact horizon statements for this same verifier, not bounds for other usages of small-prime information.

The state is the exact right diagonal through depth 64, the cumulative mark modulo the wheel product (with exact small marks kept separately), and a flag recording any earlier wall violation. No complete source-level data are smuggled in through the wheel: a cut says only the necessary divisibility condition, with the explicit exception for a mark equal to one of the wheel primes.

## Exact replay

```js
function wheelVerify(K,Q,D=64,ceiling=12000,checks=null){
 const pp=[],sv=new Uint8Array(90000);for(let i=2;pp.length<K+2;i++)if(!sv[i]){pp.push(i);for(let j=i*i;j<sv.length;j+=i)sv[j]=1;}
 const a=pp.slice(2).map((v,i)=>(v-pp[i+1])/2), wheel=pp.filter(v=>v>2&&v<=Q), M=wheel.reduce((s,v)=>s*v,1);
 const raw=[{b:[],v:3,bad:false}];let times=[],peak=1,wall=[],hot=[],full=[],cleared=0,firstCollapse=0,real=[],live=raw,stop=null;
 function key(b){return String.fromCharCode(...b);}
 for(let n=1;n<=K;n++){
  const nw=[a[n-1]],s=Math.min(real.length,D);for(let j=0;j<s;j++)nw.push(Math.abs(nw[j]-real[j]));
  real=nw;const colors=nw.map(x=>x&7), S=new Map();
  let bmax=0,apex=0;
  for(const old of live){
   for(let u=colors[0]||8;u<=36;u+=8){
    const p=old.v+2*u;if((checks===null||checks.has(n))&&wheel.some(q=>p!==q&&p%q===0))continue;
    const d=[u];let ok=true;
    for(let q=1;q<colors.length;q++){const x=Math.abs(d[q-1]-old.b[q-1]);if((x&7)!==colors[q]){ok=false;break;}d.push(x);}
    if(!ok)continue;
    const v=p<=Q?p:p%M+M+Q;
    // Keep a representative endpoint; once above Q only its residues matter.
    const bad=old.bad||(n<=D+1&&d.at(-1)>1);
    const k=key(d)+"|"+v+(bad?"y":"n");if(S.has(k))continue;
    S.set(k,{b:d,v:p,bad});
    if(n<=D+1)apex=Math.max(apex,d.at(-1));else bmax=Math.max(bmax,d.at(-1));
   }
  }
  if(!S.size)throw Error("lost actual fold at "+n);
  if(n<=D+1&&apex>1)wall.push([n-1,apex]);
  if((n<=D+1?false:bmax>1))hot.push([n,bmax]);
  live=[...S.values()];peak=Math.max(peak,live.length);
  const nb=live.reduce((s,x)=>s+Number(x.bad),0);
  if(n>=D+1&&!nb&&!cleared)cleared=n;
  if(n>=D+1&&live.length===1&&!firstCollapse)firstCollapse=n;
  if(n%64===0||n<=10)times.push([n,live.length,live.reduce((s,x)=>s+Number(x.bad),0)]);
  if(live.length>ceiling){stop=n;break;}
 }
 return {K,Q,D,peak,wall,hot:hot.slice(0,20),hotCount:hot.length,stop,cleared,firstCollapse,later:times.slice(-12),numBad:live.reduce((s,x)=>s+Number(x.bad),0)};
}
let hit=[], trials=0;
for(let mask=0;mask<31;mask++){
 const bank=Array.from({length:5},(_,i)=>i+1).filter((_,i)=>mask>>i&1);
 const r=wheelVerify(217,7,64,30000,new Set(bank));
 if(r.stop!==null)throw Error("cutoff in exhaustive run");
 if(!r.numBad)hit.push(bank.join());
 trials++;
}
if(trials!==31||hit.join("|")!=="1,3,4,5")throw Error("screen minimum");
for(const [Q,n,bad] of [[3,217,1],[5,9,60],[7,5,420]]){
 const a=wheelVerify(217,Q,64,30000,new Set(Array.from({length:n},(_,i)=>i+1)));
 const b=wheelVerify(217,Q,64,30000,new Set(Array.from({length:n-1},(_,i)=>i+1)));
 if(a.stop!==null||b.stop!==null||a.numBad!==0||b.numBad!==bad)throw Error("prefix boundary");
}
```
