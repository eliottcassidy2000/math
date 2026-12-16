# The exact prime-label cap for nine flags at 561 reserves

At four actual losses and two false flags, [the sharp frontier](https://github.com/eliottcassidy2000/math/blob/2e6fcef1370cdbc0cfda7006b5b22f257f07118c/research/gilbreath-shift-fifteen-joint-two-false-flag-frontier.md) gives 561 reserves and nine adaptive reads. [Weil's two-batch strategy](https://github.com/eliottcassidy2000/math/blob/476dfa12e2373ecd7c172fb4a274d9635e0fd790/research/gilbreath-shift-fifteen-two-round-flag-frontier.md) reaches that depth using physical slots at sites 64 and 70, without optimizing the largest queried prime. **That exact prime cap is 197**, with either two batches or unrestricted adaptivity at depth nine. It is independent of the much larger cap 4297 on the stored reserve bank. The six-read option at storage 562 already has label cap 181.

## Necessity

The source classifies the only two 561-prime incidence profiles at this loss/error budget. The first cannot reach nine even with every flag available. In the second, an exact adversarial replay rules out depth nine on the full remaining stock if we hide **any one** of the three reserve flags at 64 or at 70. It suffices to remove one representative of each triple: the truth columns within a triple agree and the stock is once-only. The same replay shows prime 5 is mandatory but it is below the desired cap.

No reserve prime >109 can pair half-offset 64 or 70 with another interior position: adding or subtracting such a prime leaves the span 0 through 170. In a 561-prime realization all ten small reserve primes 113 through 167 must be spent on double hits, by the incidence lower bound in the linked frontier. Hence all six mandatory guards at 64 and 70 use distinct primes >170. The sixth such prime is 197.

## Attainment

The following assignment of the ten double-hit primes leaves the needed flags at 37 and 46 available early and all other guards can be completed with the next singleton primes. Use **173,179,181** at site 70, and **191,193,197** at site 64. Prime **127** covers site 37. Read 173,179,181 first. If the number of reported losses is:

- Zero: query 3,5,11,191,193,197.
- One or two: query 5,11,41,127,191,193.
- Three: choose a surviving class immediately without another read.

The source's four-class loss model only requires checking dangerous worlds. At any complete transcript choose a class not killed by any dangerous world within distance two. The replay checks every binary transcript, all distinct physical labels, the reserve matching and admission of the optimum profile. It uses the fixed four CRT completions and does not verify endpoint primality.

## Replay

The grouped recursion permits arbitrary batch counts and reduces identical truth columns without identifying physical slots. Allowing nine batches includes all fully adaptive trees, and the lower check uses that freedom.
```js

const starts=["276717310961387024036924669692583592489540343","115744111070402560080508270757486291531965543","180114633706432652547716264530048736325885553","105444218720505187697860336410884988326952133"],E=[0,15,32,54,77,92,125,140,155,170],X=Array.from({length:169},(_,j)=>j+1).filter(x=>!E.includes(x));
const prime=p=>p>=2&&Array.from({length:Math.max(0,Math.floor(Math.sqrt(p))-1)},(_,k)=>k+2).every(d=>p%d);
const P=Array.from({length:107},(_,i)=>i+3).filter(prime),Q=Array.from({length:60},(_,i)=>i+110).filter(prime);
const D=starts.map(y=>X.map(x=>P.filter(p=>(BigInt(y)+2n*BigInt(x))%BigInt(p)===0n).length));
const d=X.map((x,i)=>Math.min(...D.map(row=>row[i])));
if([1,2,3,4,5].map(i=>d.filter(x=>x===i).length).join()!=='112,36,9,2,2')throw Error('bad minimum');
const legal=(p,x)=>E.every(y=>(x-y)%p);
const V=X.map(x=>[x,starts.map(y=>P.filter(p=>(BigInt(y)+2n*BigInt(x))%BigInt(p)===0n))]).filter(([x,a])=>a.some(b=>b.join()!==a[0].join()));
const shapes=[[1,0,2,2,3,3,4,4,4,2],[2,0,2,1,3,3,4,4,4,2]];
function study(profile,t=2,omit=[]){
 const supp=[0,1,2,3].map(i=>V.map(([x,b],j)=>[...b[i],...Array.from({length:profile[j]},(_,k)=>10000+100*j+k)].sort((a,b)=>a-b))).map(r=>r.filter(z=>z.length<=4));
 if(supp.flat().some(z=>z.length!==4))throw Error("unsupported");
 const worlds=[...new Map(supp.flat().map(S=>[S.join(),S])).values()];
 const fail=worlds.map(S=>supp.reduce((b,z,i)=>b|(z.some(T=>T.join()===S.join())?1<<i:0),0));
 const all=(1<<worlds.length)-1,group=new Map;for(const p of new Set(worlds.flat())){if(omit.includes(p))continue;const z=worlds.reduce((a,S,i)=>a|(S.includes(p)?1<<i:0),0);if(z===0||z===all)continue;if(!group.has(z))group.set(z,[]);group.get(z).push(p);}
 const M=[...group.keys()],A=[...group.values()].map(z=>z.length);
 const dead=Array(1<<worlds.length).fill(false);for(let i=1;i<dead.length;i++){let m=0;for(let j=0;j<worlds.length;j++)if(i>>j&1)m|=fail[j];dead[i]=m===15;}
 const union=ss=>ss.reduce((a,b)=>a|b,0);
 function moved(S,col,n,j){return S.map((_,i)=>((S[i-j]??0)&~M[col])|((S[i-(n-j)]??0)&M[col]));}
 function counts(a,h,yes){const v=[];function f(i,k){if(i===a.length)return k===0&&yes(v);for(let j=Math.max(0,k-a.slice(i+1).reduce((x,y)=>x+y,0));j<=Math.min(k,a[i]);j++){v.push(j);if(f(i+1,k-j))return true;v.pop();}return false;}return f(0,h);}
 function transcripts(S,v,yes){function f(i,T){if(!dead[union(T)])return true;if(i===v.length)return yes(T);for(let j=0;j<=v[i];j++)if(!f(i+1,moved(T,i,v[i],j)))return false;return true;}return f(0,S);}
 const memo=new Map;let ticks=0;
 function possible(S,R,h,b){
  if(!dead[union(S)])return true;if(!h||!b)return false;
  const key=S.join()+"/"+R.join()+"/"+h+"/"+b;if(memo.has(key))return memo.get(key);ticks++;
  const H=Math.min(h,R.reduce((x,y)=>x+y,0));let best=false;
  if(b===1){best=counts(R,H,v=>transcripts(S,v,()=>false));}
  else for(let k=1;k<=H;k++){
   if(counts(R,k,v=>{const U=R.map((r,i)=>r-v[i]);return transcripts(S,v,T=>possible(T,U,h-k,b-1));})){best=true;break;}
  }
  memo.set(key,best);return best;
 }
 return {P:(h,b)=>possible([all,...Array(t).fill(0)],A,h,b),ticks:()=>ticks,groups:[...group.values()],A};
}

if(study(shapes[0]).P(9,9))throw Error("profile A");
for(const q of [10400,10500,5])if(study(shapes[1],2,[q]).P(9,9))throw Error("mandatory flag");
if(!study(shapes[1]).P(9,2))throw Error("two batches");
const profile=shapes[1],variable=new Map(V.map(([x],i)=>[x,profile[i]]));
const demand=new Map(X.map((x,i)=>[x,variable.has(x)?variable.get(x):Math.max(0,5-d[i])]));
const R=new Map(X.map(x=>[x,[]])), pairs=[[167,1,168],[163,1,164],[157,1,158],[151,2,153],[149,2,151],[137,2,139],[139,3,142],[131,3,134],[127,37,164],[113,46,159]];
function buy(p,...sites){if(sites.some(x=>!legal(p,x)||!(demand.get(x)>0)))throw Error("reserve");for(const x of sites){demand.set(x,demand.get(x)-1);R.get(x).push(p);}}
for(const [p,x,y] of pairs){if(y-x!==p||!Q.includes(p))throw Error("pair");buy(p,x,y);}
for(const p of [173,179,181])buy(p,70);
for(const p of [191,193,197])buy(p,64);
let p=197;for(const x of X)while(demand.get(x)>0){for(p++;!prime(p);p++);buy(p,x);}
if(p!==4297||new Set([...R.values()].flat()).size!==561||!R.get(37).includes(127))throw Error("physical stock");
const W=starts.map(y=>V.flatMap(([x,b])=>{const q=[...P.filter(p=>(BigInt(y)+2n*BigInt(x))%BigInt(p)===0n),...R.get(x)].sort((a,b)=>a-b);return q.length<=4?[q]:[];}));
const L=[...new Map(W.flat().map(q=>[q.join(),q])).values()], F=L.map(q=>W.reduce((m,a,i)=>m|(a.some(t=>t.join()===q.join())?1<<i:0),0));
const a=[173,179,181],tails=[[3,5,11,191,193,197],[5,11,41,127,191,193],[5,11,41,127,191,193],[]];
const pop=n=>{let c=0;for(;n;n&=n-1)c++;return c;};
for(let b=0;b<8;b++){const Q=[...a,...tails[pop(b)]];
 if(new Set(Q).size!==Q.length||Math.max(...Q)>197)throw Error("physical labels");
 for(let c=0;c<1<<(Q.length-3);c++){
  const m=b|(c<<3);
  const kill=L.reduce((o,q,i)=>{let z=0;Q.forEach((p,j)=>z|=Number(q.includes(p))<<j);return o|(pop(z^m)<=2?F[i]:0);},0);
  if(kill===15)throw Error("no safe choice");
 }
}
```
