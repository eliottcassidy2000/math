# A missing flag report does not raise the queried-prime cap

Use the [four pinned shift-15 completions](https://github.com/eliottcassidy2000/math/blob/2e6fcef1370cdbc0cfda7006b5b22f257f07118c/research/gilbreath-shift-fifteen-joint-two-false-flag-frontier.md) and 561 stored reserve primes, allowing four real bucket losses, two wrong flag reports and one indicated missing report. The [mixed-fault frontier](https://github.com/eliottcassidy2000/math/blob/665576110c0afdb183f50e2073a28238431c183c/research/gilbreath-shift-fifteen-false-flags-and-located-report-erasures.md) gives 12 adaptive/14 fixed reads; [Cauchy's two-batch check](https://github.com/eliottcassidy2000/math/blob/7bad767c8248b328758de60d07201ef4064e8ddd/research/gilbreath-shift-fifteen-missing-report-two-batch-opening.md) gives a 6+6 strategy on the better opening profile. **The least possible queried prime cap is still 197**, just as [without a missing report](https://github.com/eliottcassidy2000/math/blob/09d5b209722abb66c76a112fadeb6e5d27a34be4/research/heraclitus_gilbreath_561_reserve_nine_read_exact_label_cap.md). In fact below 197 this mixed-fault task is impossible at any depth.

## Lower bound without a tree search

In each of the two admissible 561 incidence profiles, the complete loss world at site 64 and the complete loss world at site 70 both include prime 3 and their respective three added guards. Together their killed-class masks cover all four classes. Their difference consists exactly of those six distinct guards. If one is not available to query, an adversary marks one of the five remaining differing flags missing and splits the other four differences equally between the two worlds. A single indistinguishable report is then within both budgets, yet there is no common safe class. This works for every adaptive strategy as it is an ambiguity on the entire available stock.

Neither 64 nor 70 can pair with another site at any extra prime in (109,170]; and all ten primes in that interval must be used for double hits in a 561-reserve realization. Hence all six guards must have distinct primes greater than 170. The sixth is 197.

## Physical upper bound and minimum menu

Assign 173,179,181 to site 70 and 191,193,197 to site 64. Spend 127 and 131 on the two guards at 37, 113 on the guard at 46, and 149 and 151 on the two guards at 161, using the full two-site assignments in the replay. Use increasing singleton primes for the other sites, through 4297. The source 6+6 strategy can read all relevant truth columns from this physical stock, even under a located missing report. Grouped decision replay verifies it directly.

On **this assignment** the relevant stock has 16 labels, but exactly **14** must be made available for a 12-read two-batch policy. For example drop 149 and 151. More generally drop any two of {3,17,149,151}; these are the six 14-label menus for the policy on this stock. Fewer than 14 cannot work even with feedback: if a policy uses only a given stock, a fixed reader with that stock can read it all and replay the policy, contradicting the exact fixed lower bound 14. Thus the missing report raises depth by three but keeps the prime cap and preserves the two-read gap between physical menu size and path length. This is a finite flag model on four pinned CRT classes and does not assert a ten-prime packet.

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
 function transcripts(S,v,e,yes){function f(i,T,e){if(!dead[union(T)])return true;if(i===v.length)return yes(T,e);for(let q=0;q<=Math.min(e,v[i]);q++)for(let j=0;j<=v[i]-q;j++)if(!f(i+1,moved(T,i,v[i]-q,j),e-q))return false;return true;}return f(0,S,e);}
 const memo=new Map;let ticks=0;const pairs=[];for(let i=0;i<worlds.length;i++)for(let j=0;j<i;j++)if((fail[i]|fail[j])===15)pairs.push([i,j,M.map(c=>(c>>i^c>>j)&1)]);
 function possible(S,R,h,b,e){
  if(!dead[union(S)])return true;if(!h||!b)return false;
  for(const [i,j,D] of pairs)if((union(S)>>i&1)&&(union(S)>>j&1)){
   const x=S.findIndex(m=>m>>i&1),y=S.findIndex(m=>m>>j&1);
   if(Math.min(h,R.reduce((n,v,k)=>n+D[k]*v,0))<2*t-x-y+e+1)return false;
  }
  const key=S.join()+"/"+R.join()+"/"+h+"/"+b+"/"+e;if(memo.has(key))return memo.get(key);ticks++;
  const H=Math.min(h,R.reduce((x,y)=>x+y,0));let best=false;
  if(b===1){best=counts(R,H,v=>transcripts(S,v,e,()=>false));}
  else for(let k=1;k<=H&&(b<99||k===1);k++){
   if(counts(R,k,v=>{const U=R.map((r,i)=>r-v[i]);return transcripts(S,v,e,(T,ee)=>possible(T,U,h-k,b-1,ee));})){best=true;break;}
  }
  memo.set(key,best);return best;
 }
 return {P:(h,b)=>possible([all,...Array(t).fill(0)],A,h,b,1),ticks:()=>ticks,groups:[...group.values()],A};
}

for(const a of shapes)for(const q of [10400,10500]){const R=study(a,2,[q]);if(R.P(12,99)||R.ticks()!==0)throw Error("removed guard");}
const r=shapes[1],pairs=[[113,46,159],[127,37,164],[131,37,168],[137,13,150],[139,13,152],[149,12,161],[151,10,161],[167,1,168],[163,1,164],[157,1,158]],d2=new Map(V.map(([x],i)=>[x,r[i]])),demand=new Map(X.map((x,i)=>[x,d2.has(x)?d2.get(x):Math.max(0,5-d[i])])),R=new Map(X.map(x=>[x,[]]));
function assign(p,...X){for(const x of X){if(!demand.get(x)||!legal(p,x))throw Error('assign');demand.set(x,demand.get(x)-1);R.get(x).push(p);}}
for(const [p,u,v] of pairs)assign(p,u,v);
for(const p of [173,179,181])assign(p,70);for(const p of [191,193,197])assign(p,64);
let pp=197;for(const x of X)while(demand.get(x)>0){do{pp++;}while(!prime(pp));assign(pp,x);}
const e=study(r), label=l=>l<10000?l:R.get(V[Math.floor((l-10000)/100)][0])[(l-10000)%100];
if(pp!==4297||new Set([...R.values()].flat()).size!==561||!e.P(12,2)||e.groups.flat().some(l=>label(l)>197))throw Error("stock or policy");
const I=e.groups.flat(),omit=[];
for(let i=0;i<I.length;i++)for(let j=0;j<i;j++)if(study(r,2,[I[j],I[i]]).P(12,2))omit.push([I[j],I[i]].map(label).sort((a,b)=>a-b).join("/"));
if(omit.sort().join()!==["3/17","3/149","3/151","17/149","17/151","149/151"].sort().join())throw Error("small menus");
if(study(r,2,[3,17,10900]).P(12,2))throw Error("small-menu lower");

```
