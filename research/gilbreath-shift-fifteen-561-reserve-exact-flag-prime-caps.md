# The least queried prime at the 561-reserve optimum

In the [four-class joint frontier](https://github.com/eliottcassidy2000/math/blob/2e6fcef1370cdbc0cfda7006b5b22f257f07118c/research/gilbreath-shift-fifteen-joint-two-false-flag-frontier.md), keep 561 reserve primes, at most four actual odd-bucket losses, at most two false flags, and no repeated label. Optimize both the reserve assignment and the flag reader. The exact small-label tradeoff is:

| Cap on the queried prime labels | Minimum adaptive reads | Minimum fixed reads |
|---:|---:|---:|
| Below 193 | Impossible | Impossible |
| 193 through 196 | 10, in two batches | 12 |
| At least 197 | 9, in two batches | 11 |

The same reserve assignment attains both finite rows and its largest **stored** prime remains 4297. This improves the queried cap by changing the physical assignments, not by trimming the storage or pretending a type can be reread. The [two-batch depth results](https://github.com/eliottcassidy2000/math/blob/476dfa12e2373ecd7c172fb4a274d9635e0fd790/research/gilbreath-shift-fifteen-two-round-flag-frontier.md) previously did not optimize the names of the prime flags.

## Two distinct triple guards govern the cap

At each of the two optimal count profiles, all three guards at site 64 and all three at site 70 are singleton reserve primes above 170. Indeed a prime above 109 cannot link either half-offset to another point of the 0–170 interval. The relevant domains at these two sites are disjoint. Below 193, at most four primes above 170 are available. Even allowing *all* flags at every other site, no allocation of four readable guards among sites 64 and 70 can decode. The exhaustive test only needs the maximal allocations (1,3), (2,2), (3,1); a fixed query of every available label has at least the information available to any adaptive reader. Below 197 there are at most five such primes. In both profiles neither allocation (2,3) nor (3,2) can achieve nine adaptive or eleven fixed reads. These monotone lower bounds do not assume a particular assignment for the ten small double-hit primes.

For attainment, assign 173, 179, 197 to site 64 and 181, 191, 193 to site 70. Put doubles 127 and 131 at 37, 113 at 46, and 137 and 139 at 161 (with their paired other sites). Complete the matching using 149,151,157 at lower half-offset 1 and 163,167 at lower half-offset 2; all remaining demands are singletons. Every dangerous column except the singled-out 197 is now readable by cap 193. The depth-ten two-batch and fixed-twelve policies are verified using those available columns. At cap 197 a fixed eleven-flag bank is
`3, 5, 11, 41, 127, 173, 179, 181, 191, 193, 197`.
For nine reads, first ask 181,191,193; the replay gives explicit six-flag follow-ups depending on the number of lost reports.

## Replay

The two count profiles come from the exhaustive linked frontier. A reported history only needs to track worlds capable of killing at least one class. All minimal dangerous supports in these profiles have size four, and any other possible loss set leaves all classes safe. A state records the surviving worlds with zero, one or two spent lies. It is a legal stopping state unless the union of their killed-class sets is all four. The batch recursion enumerates *submultisets of physical slots* and verifies every answer vector, not just every sequence of distinct truth columns.

```js
const starts=["276717310961387024036924669692583592489540343","115744111070402560080508270757486291531965543","180114633706432652547716264530048736325885553","105444218720505187697860336410884988326952133"],E=[0,15,32,54,77,92,125,140,155,170],X=Array.from({length:169},(_,j)=>j+1).filter(x=>!E.includes(x));
const prime=p=>p>=2&&Array.from({length:Math.max(0,Math.floor(Math.sqrt(p))-1)},(_,k)=>k+2).every(d=>p%d);
const P=Array.from({length:107},(_,i)=>i+3).filter(prime),Q=Array.from({length:60},(_,i)=>i+110).filter(prime);
const D=starts.map(y=>X.map(x=>P.filter(p=>(BigInt(y)+2n*BigInt(x))%BigInt(p)===0n).length));
const d=X.map((x,i)=>Math.min(...D.map(row=>row[i])));
if([1,2,3,4,5].map(i=>d.filter(x=>x===i).length).join()!=='112,36,9,2,2')throw Error('bad minimum');
const legal=(p,x)=>E.every(y=>(x-y)%p);
const B=starts.map(y=>X.map(x=>P.reduce((b,p,i)=>b|((BigInt(y)+2n*BigInt(x))%BigInt(p)===0n?1<<i:0),0)));
const W=X.map((x,i)=>[x,B.map(row=>row[i])]).filter(([x,a])=>a.some(b=>b!==a[0]));
const N=W.length,pop=n=>{let c=0;for(;n;n&=n-1)c++;return c;};
const V=W.map(([x,b])=>[x,b.map(m=>P.filter((_,i)=>(m>>i)&1))]);
function worldData(a){
 const s=Array.from({length:4},(_,i)=>V.flatMap(([x,b],j)=>{const S=[...b[i],...Array.from({length:a[j]},(_,k)=>10000+100*j+k)].sort((a,b)=>a-b);return S.length<=4?[S]:[];}));
 if(s.flat().some(x=>x.length!==4))throw Error("short");
 const W=[...new Map(s.flat().map(S=>[S.join(),S])).values()];
 const F=W.map(S=>s.reduce((b,L,i)=>b|(L.some(T=>S.join()===T.join())?1<<i:0),0)),all=(1<<W.length)-1;
 const G=new Map();for(const l of new Set(W.flat())){
  const m=W.reduce((s,w,i)=>s|(w.includes(l)?1<<i:0),0);if(m&&m!==all){if(!G.has(m))G.set(m,[]);G.get(m).push(l);}
 }
 const labels=[...G],sizes=labels.map(x=>x[1].length),M=labels.map(x=>x[0]);
 const dead=Array(all+1).fill(false);
 for(let n=1;n<=all;n++)dead[n]=F.reduce((s,f,i)=>s|(n>>i&1?f:0),0)===15;
 return {W,F,labels,M,sizes,dead,all};
}
function stages(D,parts,sizes=D.sizes){
 const {M,dead,all}=D;
 const step=[];let s=1;for(const n of D.sizes){step.push(s);s*=n+1;}
 const full=sizes.reduce((a,n,i)=>a+n*step[i],0), memo=new Map(), vec=new Map(),leaf=(V)=>!dead[V[0]|V[1]|V[2]];
 const upd=(V,m)=>[(V[0]&m), (V[1]&m)|(V[0]&(all^m)),(V[2]&m)|(V[1]&(all^m))];
 function menu(R,k){const key=R+":"+k;if(vec.has(key))return vec.get(key);
  const U=M.map((_,i)=>Math.floor(R/step[i])%(D.sizes[i]+1)),A=[];
  function f(i,n,c,L){if(!n){A.push([c,L]);return;}if(i===M.length)return;
   for(let t=0;t<=Math.min(U[i],n);t++)f(i+1,n-t,c+t*step[i],L.concat(Array(t).fill(M[i])));}
  f(0,k,0,[]);vec.set(key,A);return A;
 }
 function ok(V,R,j){
  if(leaf(V))return true;if(j===parts.length)return false;
  const key=j+":"+R+":"+V.join();if(memo.has(key))return memo.get(key);
  for(const [c,L] of menu(R,parts[j])){
   function check(i,X){if(leaf(X))return true;if(i===L.length)return ok(X,R-c,j+1);
    return check(i+1,upd(X,L[i]))&&check(i+1,upd(X,all^L[i]));}
   if(check(0,V)){memo.set(key,true);return true;}
  }
  memo.set(key,false);return false;
 }
 return ok([all,0,0],full,0);
}
function splits(n,k){
 if(!k)return n===0?[[]]:[];
 const a=[];for(let v=1;v<=n-k+1;v++)for(const b of splits(n-v,k-1))a.push([v,...b]);return a;
}function tails(D,first,k){
 const {M,dead,all,labels}=D,goal=Array(D.sizes.length).fill(0),out=[];
 const fidx=labels.findIndex(([m,L])=>L.includes(first)),m=M[fidx],R=D.sizes.slice();R[fidx]-=3;
 const upd=(V,m)=>[(V[0]&m),(V[1]&m)|(V[0]&(all^m)),(V[2]&m)|(V[1]&(all^m))];
 const leaf=V=>!dead[V[0]|V[1]|V[2]];
 function test(V,B,i){if(leaf(V))return true;if(i===B.length)return false;return test(upd(V,B[i]),B,i+1)&&test(upd(V,all^B[i]),B,i+1);}
 function search(V,i,n){if(!n)return test(V,goal.flatMap((v,j)=>Array(v).fill(M[j])),0)?goal.slice():null;if(i===M.length)return null;
  for(let u=0;u<=Math.min(R[i],n);u++){goal[i]=u;const s=search(V,i+1,n-u);goal[i]=0;if(s)return s;}return null;}
 for(let w=0;w<=3;w++){let Z=[all,0,0];for(let j=0;j<3;j++)Z=upd(Z,j<w?m:all^m);
 out.push(leaf(Z)?[]:search(Z,0,k));}
 return out;
}
const chosen=[2,0,2,1,3,3,4,4,4,2];
const need=X.map((x,i)=>{const j=W.findIndex(([y])=>x===y);return j<0?Math.max(0,5-d[i]):chosen[j];});
const bank=[[113,46],[127,37],[131,37],[137,24],[139,22]];
function take(p,y,w){
 const i=X.indexOf(y),j=X.indexOf(w);if(i<0||j<0||!need[i]||!need[j]||!legal(p,y)||w-y!==p)return false;
 need[i]--;need[j]--;return true;
}
for(const [p,y] of bank)if(!take(p,y,y+p))throw Error("forced double");
const free=Q.filter(p=>!bank.some(([q])=>p===q));
function match(i){
 if(i===free.length)return true;
 for(const y of X){const p=free[i];if(!take(p,y,y+p))continue;
  bank.push([p,y]);if(match(i+1))return true;
  bank.pop();need[X.indexOf(y)]++;need[X.indexOf(y+p)]++;
 }
 return false;
}
if(!match(0))throw Error("matching");
let p=170;
for(const y of [64,64,70,70,70,64]){if(!need[X.indexOf(y)])throw Error("guard");while(!prime(++p)){}bank.push([p,y]);need[X.indexOf(y)]--;}
const cap=p;
for(const y of X)while(need[X.indexOf(y)]){while(!prime(++p)){}bank.push([p,y]);need[X.indexOf(y)]--;}
if(bank.length!==561||p!==4297||cap!==197||new Set(bank.map(x=>x[0])).size!==561||
 bank.some(([p,y])=>!legal(p,y)||W.filter(([x])=>(x-y)%p===0).length>1))throw Error("bank");
const counts=X.map(x=>bank.filter(([p,y])=>(x-y)%p===0).length);
for(const [i,x] of X.entries()){
 const j=W.findIndex(([y])=>x===y),z=j<0?Math.max(0,5-d[i]):chosen[j];
 if(counts[i]!==z)throw Error("site count");
}

const profiles=[[1,0,2,2,3,3,4,4,4,2],[2,0,2,1,3,3,4,4,4,2]];
const out=profiles.map(a=>{
 const Z=worldData(a),s=Z.labels.findIndex(([m,L])=>L.includes(10500)),t=Z.labels.findIndex(([m,L])=>L.includes(10400));
 function avail(i,j){const U=Z.sizes.slice();U[s]=i;U[t]=j;return U;}
 for(const [i,j] of [[1,3],[2,2],[3,1]]){
   const U=avail(i,j);if(stages(Z,[U.reduce((a,b)=>a+b,0)],U))throw Error('cap below 193');
 }
 for(const [i,j] of [[2,3],[3,2]]){
   const U=avail(i,j);
   if(stages(Z,Array(9).fill(1),U)||stages(Z,[11],U))throw Error('cap below 197');
 }
 return [stages(Z,[3,7],avail(3,2)),stages(Z,[12],avail(3,2)),stages(Z,[3,6]),stages(Z,[11])];
});
if(JSON.stringify(out[1])!=='[true,true,true,true]')throw Error('upper bounds');
const Z=worldData(chosen);
const prefix=[181,191,193], fixed=[3,5,11,41,127,173,179,181,191,193,197];
const map=new Map();
for(const [j,[y]] of W.entries()){
 const L=bank.filter(([p,x])=>(x-y)%p===0).map(([p])=>p).sort((a,b)=>a-b);
 for(const [k,p] of L.entries())map.set(10000+100*j+k,p);
}
const physically=Z.labels.map(([m,L])=>[m,L.map(p=>map.get(p)??p)]);
function mask(q){const a=physically.find(([m,L])=>L.includes(q));if(!a)throw Error('missing label '+q);return a[0];}
if(!prefix.every(p=>mask(p)===mask(181)))throw Error('first batch label');
function noDead(V,L,j=0){
 if(!Z.dead[V[0]|V[1]|V[2]])return true;
 if(j===L.length)return false;
 const m=mask(L[j]),u=Z.all^m;
 return noDead(V.map((x,i)=>(x&m)|((V[i-1]??0)&u)),L,j+1)&&
        noDead(V.map((x,i)=>(x&u)|((V[i-1]??0)&m)),L,j+1);
}
if(!noDead([Z.all,0,0],fixed))throw Error('fixed bank');
const tail=[[5,11,17,173,179,197],[5,11,173,179,41,127],[11,113,173,179,41,127],[]];
for(let w=0;w<=3;w++){
 let U=[Z.all,0,0];for(let i=0;i<3;i++){const m=i<w?mask(181):Z.all^mask(181);U=U.map((x,j)=>(x&m)|((U[j-1]??0)&(Z.all^m)));}
 if(new Set([...prefix,...tail[w]]).size!==3+tail[w].length||!noDead(U,tail[w]))throw Error('two-batch physical policy');
}

```
