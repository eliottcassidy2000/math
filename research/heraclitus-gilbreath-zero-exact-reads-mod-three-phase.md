# Zero exact source reads after a mod-three prime check

2026-12-19. On the measured 8,192-half-gap panel starting at prime 3 and ending at 84,053, **no exact source gap or extra prime anchor is needed** after adding a necessary prime condition: the cumulative marks at specified positive cuts are not divisible by 3. The inputs are positivity of source half-gaps, common cap 36, starting mark 3, and the observed mod-8 triangle colors through row 64, **including the wall colors**. This result does not derive those colors or the cap from primality and is not a proof of the infinite wall.

This complements [the one-read lower bound in the unrestricted bounded color-tape model](https://github.com/eliottcassidy2000/math/blob/2ff9c5ecd556daddaa8f2f546e80f65e4dbbdf8e/research/gilbreath-one-exact-read-sharp-for-bounded-color-tape.md): the extra divisibility condition changes the admissible input family. Mod 3 alone is not claimed to suffice without the supplied mod-8 tape.

## The right-boundary automaton

After n sources, keep the exact right diagonal of the fold, through depth k=min(n−1,64), the current cumulative mark modulo 3, and a Boolean flag for whether any of the first 65 wall values (depths 0 through 64) exceeded 1. Appending a candidate source x sets the new bottom diagonal entry to x; the successive diagonal entries are the literal absolute differences with the corresponding entries of the old diagonal. Reject any mismatch of the supplied color. At a screened cut reject a cumulative mark divisible by 3. The fixed initial mark is 3, so any candidate later mark is greater than 3 and cannot be a valid prime if it is divisible by 3.

The recurrence is deterministic on the retained state and the appended source; equality of retained states therefore preserves all future feasibility and the recorded flag. So merging states by the entire diagonal, phase, and flag is exact for the truncated-color model. This is a finite feasibility scan, not a statistical inference from primes.

## Two independently checkable pieces

1. Up through cut 217, impose the mod-three condition at the 29 cuts listed below. Every surviving state has a clear flag. Thus any 8,192-source tape satisfying those same 29 conditions and colors has each early wall value at most 1. Proper prefixes can have flagged states, so it is important to use the later consistency test, not reject a speculative early prefix outright. Deletion of any one of these 29 conditions admits a flagged state at cut 217; that is inclusion-minimal for the stated prefix certificate, not a global minimum across later checks.
2. On the whole 8,192-source panel, perform the same boundary scan with **no** residue-phase checks. Whenever the append creates a row-64 cell, its candidate integer is at most 1. This holds even for flagged states. The largest state count is 3,031, so this binary reset needs no arithmetic-wheel assumption. All later rows are literal XORs of binary values and remain binary.

In combination, these certify all wall depths with no quantified source magnitudes beyond the common cap and the supplied colors. They use divisibility at early marks only, not any numerical value or exact prime anchor there.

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
const marks=[25,30,38,42,44,49,54,61,76,88,96,110,137,139,145,148,157,158,164,168,170,184,185,202,211,212,215,216,217];
const clean=wheelVerify(8192,0,64);
if(clean.stop!==null||clean.peak!==3031||clean.hotCount||clean.numBad!==19)throw Error("binary reset");
const prefix=wheelVerify(217,3,64,30000,new Set(marks));
if(prefix.stop!==null||prefix.numBad!==0||prefix.cleared!==217)throw Error("wheel certificate");
for(const v of marks){
 const bad=wheelVerify(217,3,64,30000,new Set(marks.filter(x=>x!==v)));
 if(bad.stop!==null||bad.numBad!==(v===212?2:1))throw Error("individual screen");
}
```
