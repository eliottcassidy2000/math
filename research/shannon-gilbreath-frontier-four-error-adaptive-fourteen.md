# Four wrong frontier reports: the full adaptive optimum is fourteen

In the [trusted-span full-wheel setup](https://github.com/eliottcassidy2000/math/blob/20c94a084f03ec17bd4e4f5167c4c306821fddfa/research/shannon-gilbreath-frontier-three-four-errors-and-ceiling.md), read all 43 third-row entries, then adaptively query additional named physical addresses in rows 0–2 or prefix positions. With four erroneous reports anywhere, the sharp worst-case number of extra checks is **14**, versus 32 fixed physical checks. [Hadamard's exact-row adversary](https://github.com/eliottcassidy2000/math/blob/4be3010da8fc1b2e21b01f501639fe6e186f6b3c/research/gilbreath-exact-row-three-four-lie-adaptive-budget.md) proves 14 necessary; the computation below proves that no nonexact initial row needs more.

More explicitly, the 126 outsiders within distance eight of the target third row and the two reference tapes are the only candidates relevant to ambiguous transcripts. A transcript is reachable from the reference by at most four alterations, and it need only be considered if it is also in some outsider's radius-four ball. For each outsider enumerate the changed positions inside and outside its original mismatch support: an inward change either spends a reference error with no gain for that outsider or removes one of its mismatches, while an outside change spends an error for both. Counting remaining budgets this gives **2,890** distinct ambiguous initial profiles. Only **242** are maximal in the coordinatewise order on surviving error budgets (an excluded tape has budget −1). Solving the decision game on those 242 profiles proves the upper bound for all their weaker profiles.

The exact decision recursion is the [three-error recursion](https://github.com/eliottcassidy2000/math/blob/725c641bd9bc2758711251b502761fffc8aad38e/research/shannon-gilbreath-frontier-three-error-adaptive-nine.md), with two safe prunes. For each target and rival that remain, if their remaining errors cover the number of available addresses that distinguish them, they can impersonate one another on every future query. Otherwise, along the target's exact-response transcript, a rival with residual allowance b needs b+1 separating queries to remove it. Adding those demands over any disjoint collection of supports and then adding the residual target allowance gives a lower bound by Hadamard's last-elimination argument. Both prunes only reject infeasible depths; each positive answer still checks every result of its chosen physical query. Queries inducing the same partition on the current candidates can be tried in just one order because later states are subsets of those candidates. All available counts are retained, so no raw address is reused.

The full adaptive spectrum in this model is now **0, 2, 5, 9, 14** extra checks at error counts 0 through 4, then impossibility at 5. This is an exact inverse observation result for congruence-admissible tapes, not a statement about prime adjacency.

```js
const O=[0,10,12,16,18,28,30,36,40,42,46,52,60,66,72,78,88,96,100,106,112,120,130,138,148,156,166,168,178,186,196,198,208,210,220,228,238,240,250,252,256,262,270,276,280,282,292], T=O.map(x=>x===78?82:x);
const D=a=>a.slice(1).map((x,i)=>Math.abs(x-a[i]));
const W=D(D(D(D(O).map(x=>x/2)))), P=[3,5,7,11,13,17,19,23,29,31,37,41,43,47];
const g=[],pos=[0],R=[], ab=Math.abs;
const out=(a,b,c,d)=>ab(ab(ab(d-c)-ab(c-b))-ab(ab(c-b)-ab(b-a)));
const bit=i=>1n<<BigInt(i);
function dfs(s,m,e,k){
  let i=g.length;
  if(i===46){
    if(!P.some(p=>new Set(pos.map(x=>x%p)).size===p)) R.push([e,k,pos.slice()]);
    return;
  }
  for(let x=1;x<=5;x++){
    const z=s+2*x,r=45-i,j=i-3;
    if(z+2*r>292||z+10*r<292)continue;
    const b=i>=3&&out(g[i-3],g[i-2],g[i-1],x)!==W[j];
    if(b&&k===8)continue;
    const n=m.map((a,h)=>a&~(1<<(z%P[h])));
    if(!n.every(Boolean))continue;
    g.push(x);pos.push(z);dfs(z,n,b?e|bit(j):e,k+Number(b));g.pop();pos.pop();
  }
}
dfs(0,P.slice(0,4).map(p=>((1<<p)-1)^1),0n,0);

const src=[a=>a,D,a=>D(D(a)),a=>{let p=0;return a.map(x=>p+=2*x)}];
const gaps=p=>D(p).map(x=>x/2);
const rec=[];
for(let d=0;d<4;d++)for(let i=0;i<src[d](gaps(O)).length;i++)rec.push([d,i]);
let mp=new Map(), hist={};const bit0=i=>1n<<BigInt(i), pop=x=>{let y=0;for(;x;x&=x-1n)y++;return y;};
for(const [e,k,p] of R)if(k){hist[k]=(hist[k]||0)+1;for(const q of [O,T]){
 const v=rec.reduce((b,[d,i],j)=>src[d](gaps(p))[i]===src[d](gaps(q))[i]?b:b|bit0(j),0n);
 if(!mp.has(v)||mp.get(v)<9-k)mp.set(v,9-k);
}}
const Z=[...mp].filter(([x,d])=>![...mp].some(([y,e])=>x!==y&&(x&y)===y&&e>=d));
function find(t){
 const seen=new Set;
 function recu(S,l) {
  if(seen.has(S))return null;seen.add(S);
  let req=Z.map(([x,d])=>[x&~S,d-pop(x&S)]).filter(([,d])=>d>0);
  if(!req.length)return S;
  if(req.some(([x,d])=>pop(x)<d)||req.some(([,d])=>d>l))return null;
  req=req.sort(([x,d],[y,e])=>(pop(x)-d)-(pop(y)-e));
  let low=0,F=0n;for(const [x,d] of req)if((x&F)===0n){F|=x;low+=d;}if(low>l)return null;
  let [ss,h]=req[0];for(let q=ss;q;q&=q-1n){const b=q&-q;const a=recu(S|b,l-1);if(a!==null)return a;}
  return null;
 }
 return [recu(0n,t),seen.size];
}

const NN=R.length, T0=R.map(([e,k,p])=>k===0), words=R.map(([e,k,p])=>D(D(D(gaps(p)))));
const profiles=new Map,near=(a,b)=>a.reduce((s,x,i)=>s+Number(x!==b[i]),0);

const q=[...W], d=words.map(w=>4-near(w,W));
const alphabet=W.map((v,j)=>[...new Set(words.map(w=>w[j]).filter(x=>x!==v)),4]);
const delta=W.map((v,j)=>alphabet[j].map(x=>words.map(w=>Number(w[j]!==v)-Number(w[j]!==x))));
const take=(j,i,sgn)=>{const D=delta[j][i];for(let u=0;u<d.length;u++)d[u]+=sgn*D[u];};
function keep(){
 const a=d.map(x=>x<0?"x":x),key=a.join("");
 if(!profiles.has(key))profiles.set(key,{d:[...d],q:[...q]});
}
function around(w){
 let J=w.flatMap((x,i)=>x===W[i]?[]:[i]), ext=W.flatMap((x,i)=>w[i]===W[i]?[i]:[]);
 function inside(z,b,dr){
  if(b>4)return;
  if(z===J.length){if(dr<=4)outside(0,Math.min(4-b,4-dr));return;}
  const j=J[z];
  inside(z+1,b,dr);
  for(let i=0;i<alphabet[j].length;i++){
    q[j]=alphabet[j][i];take(j,i,1);inside(z+1,b+1,dr-Number(q[j]===w[j]));take(j,i,-1);q[j]=W[j];
  }
 }
 function outside(z,r){
   keep();if(!r)return;
   for(let z0=z;z0<ext.length;z0++){
     const j=ext[z0];for(let i=0;i<alphabet[j].length;i++){
      q[j]=alphabet[j][i];take(j,i,1);outside(z0+1,r-1);take(j,i,-1);q[j]=W[j];
     }
   }
 }
 inside(0,0,J.length);
}
for(let i=0;i<words.length;i++)if(!T0[i])around(words[i]);
const answers=rec.map(([d,i])=>R.map(([e,k,p])=>src[d](gaps(p))[i]));
let parts=new Map;for(let j=0;j<answers.length;j++){
const h=answers[j],u=[...new Set(h)],k=h.map(x=>u.indexOf(x)).join(",");if(!parts.has(k))parts.set(k,{h,j,count:0});parts.get(k).count++;}
const pool=[...parts.values()].filter(x=>new Set(x.h).size>1);
function solve(B,K){
 let memo=new Map(),used=pool.map(p=>p.count);
 function go(d,k){
 let y=false,n=false;
 for(let i=0;i<d.length;i++) if(d[i]>=0){if(T0[i])y=true;else n=true;}
 if(!(y&&n))return -1;
 if(k===0)return -2;
 for(let i=0;i<d.length;i++)if(d[i]>=0&&T0[i])for(let j=0;j<d.length;j++)if(d[j]>=0&&!T0[j]&&d[i]+d[j]>=k)return -2;
 
 for(let i=0;i<d.length;i++)if(T0[i]&&d[i]>=0){
 const obs=[];for(let j=0;j<d.length;j++)if(!T0[j]&&d[j]>=0){
   let x=0n,n=0;
   for(let z=0;z<pool.length;z++)if(used[z]&&pool[z].h[i]!==pool[z].h[j]){x|=1n<<BigInt(z);n+=used[z];}
   if(n<=d[i]+d[j])return -2;
   obs.push([x,d[j]+1,n]);
 }
 obs.sort((a,b)=>(a[2]-a[1])-(b[2]-b[1]));
 let V=0n,L=d[i];for(const [x,k] of obs)if(!(x&V)){V|=x;L+=k;}
 if(L>k)return -2;
 }
 const all=d.flatMap((v,i)=>v>=0?[i]:[]);
 const mem=d.map(x=>x<0?"x":x).join("")+"/"+k+"/"+used.join(".");
 if(memo.has(mem))return memo.get(mem);
 let choices=[],equiv=new Set;
 for(let t=0;t<pool.length;t++)if(used[t]){
  const h=pool[t].h, so=new Set(all.map(i=>h[i]));if(so.size<2)continue;
 const uu=[...so],key=all.map(i=>uu.indexOf(h[i])).join(',');if(equiv.has(key))continue;equiv.add(key); 
  so.add(-1);let q=[];
  for(let v of so){let a=d.map((z,i)=>z>=0?z-Number(h[i]!==v):-1);
    q.push([a,a.reduce((s,w)=>s+Math.max(0,w+1),0)]);}
  choices.push([t,q.sort((a,b)=>b[1]-a[1])]);
 }
 choices.sort((a,b)=>a[1][0][1]-b[1][0][1]);
 for(const [t,q] of choices){used[t]--;let y=q.every(([a])=>go(a,k-1)!==-2);used[t]++;if(y){memo.set(mem,t);return t;}}
 memo.set(mem,-2);return -2;
 }
 return [go(B,K),memo.size];
}

const ALL=[...profiles.values()].map(o=>({...o,b:Array.from({length:5},(_,j)=>o.d.reduce((a,d,i)=>d>=j?a|1n<<BigInt(i):a,0n))}));
const MAX=ALL.filter((o,i)=>!ALL.some((p,j)=>i!==j&&o.b.every((b,z)=>(b&~p.b[z])===0n)));
if(R.length!==128||ALL.length!==2890||MAX.length!==242||MAX.some(p=>solve(p.d,14)[0]===-2))
 throw Error("adaptive four-error bound");
```
