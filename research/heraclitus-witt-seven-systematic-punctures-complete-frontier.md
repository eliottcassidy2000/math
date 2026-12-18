# The complete seven-puncture systematic frontier: 5, 7, or 9 marks

Delete a named seven-word set from Q5 and append three bits to each of the other 25 words. Require the induced Q8 graph on the lift to be a matching plus isolates, with no pair at distance two. Extending [Hardy's exact nine-mark census](https://github.com/eliottcassidy2000/math/blob/d890bbdd295797a774887948825956636d99feea/research/hardy-split-witt-seven-puncture-systematic-frontier.md), the full optimum by deletion set is:

| Maximum isolated marks | Labelled masks |
|---:|---:|
| 5 | 1,312 |
| 7 | 3,246,304 |
| 9 | 118,240 |

The six five-mark isometry classes have representatives (decimal words) and sizes:
~~~text
0,1,2,3,4,8,16 : 320
0,1,2,4,7,8,16 : 320
0,1,2,4,8,15,16 : 160
0,1,2,4,8,15,31 : 160
0,1,2,4,8,16,31 : 32
0,1,2,4,15,23,31 : 320
~~~

## Lower bounds from an entire matching bank, not just axes

A full systematic Q5-to-Q8 lift consists of two perfect parity shores. A perfect parity shore covers every opposite-parity word once by the 8 neighbors of each of its 16 centers. Conversely those disjoint neighborhoods are exactly the condition of distance at least four within a shore. An exact-cover search for normalized even shores containing zero finds 30; translating gives precisely 240 of each parity. Complementary injective projections produce 5,760 full systematic lifts. In each, the two perfect shores match across projected edges, since a contact along an appended bit would duplicate its projected word. Deduplicating the projected matchings gives 105 (5 use one direction, 60 use two, 40 use four). A full lift with d matched edges having both endpoints deleted leaves 7−2d isolated marks: each of the seven removed words either frees its unique partner or belongs to one of the d discarded pairs.

The 5 axial matchings leave 155,232 masks with no seven-mark witness. Testing the other projected matchings drops this to 1,312; each still has a matching with only one fully deleted edge, hence a five-mark lift. The survivors form exactly the six orbits above. This step alone gives lower bounds; seven marks might otherwise be attainable by lifts without a full systematic parent.

## Why the six remaining classes cannot get seven by any lift

Unrestricted suffix assignment is a small constraint problem on each of the six representatives. At projected distance two, disallow equal suffixes; at distance one, disallow suffix distance one, and permit equal suffixes only if neither endpoint already has a contact. More distant pairs never impose either constraint. Once a contact forms, remove its suffix from all other projected neighbors of its endpoints. These conditions are both necessary and sufficient and are enforced by the replay. One may fix the first suffix to zero by a global XOR of the three new coordinates. To get at least seven marks, at most nine contact pairs may form. Exhausting this tree gives no lift on each of the six shapes. The complete tree visits 8,405; 8,651; 9,299; 9,543; 10,631; and 10,923 nodes respectively. No appeal to a full systematic parent is made in this upper bound. Subtract the six orbits and Hardy's nine-mark masks from `binom(32,7)` to obtain the seven-mark count.

The projection is exact for reading which endpoints a deletion frees, but a single axis loses most of the rescuing matchings, and the full-parent model alone does not upper bound all systematic lifts. This is a finite frontier, not a statement about higher cubes or arithmetic gluing.

## Standalone JavaScript replay of the five-mark frontier
~~~js
const pop=x=>{let r=0;for(;x;x&=x-1)r++;return r};
const vs=n=>Array.from({length:n},(_,x)=>x), V=vs(256);
const E=V.filter(x=>!(pop(x)&1)), O=V.filter(x=>pop(x)&1);
const cv=V.map(x=>O.reduce((s,y,i)=>pop(x^y)===1?s|1n<<BigInt(i):s,0n));
const nb=O.map(y=>E.filter(x=>pop(x^y)===1)), anchored=[];
function cover(U,S){
 if(S.length===16){anchored.push(S);return;}
 let best;
 for(let i=0;i<128;i++)if(!(U>>BigInt(i)&1n)){
  const L=nb[i].filter(x=>!(U&cv[x]));
  if(!L.length)return;
  if(!best||L.length<best.length)best=L;
  if(L.length===1)break;
 }
 for(const x of best)cover(U|cv[x],[...S,x]);
}
cover(cv[0],[0]);
const key=L=>L.slice().sort((x,y)=>x-y).join(',');
const banks=[new Map(),new Map()];
for(const S of anchored)for(const t of V){
 const L=S.map(x=>x^t);banks[pop(t)&1].set(key(L),L);
}
const mask=L=>L.reduce((z,x)=>z|1<<x,0);
const M=new Map;let full=0;
for(const A of banks[0].values()){
 const a=mask(A.map(x=>x&31));if(pop(a)!==16)continue;
 for(const B of banks[1].values()){
  if((a|mask(B.map(x=>x&31)))!==-1)continue;
  full++;const bs=new Set(B), m=Array(32);
  for(const x of A){
   const Y=vs(8).map(i=>x^1<<i).filter(y=>bs.has(y));
   if(Y.length!==1||(Y[0]^x)>=32)throw Error('contact');
   const y=Y[0];m[x&31]=y&31;m[y&31]=x&31;
  }
  M.set(m.join(','),m);
 }
}
if([anchored.length,...banks.map(b=>b.size),full,M.size].join()!=='30,240,240,5760,105')throw Error('bank');
const edge=[...M.values()].map(m=>m.flatMap((y,x)=>x<y?[1<<x|1<<y]:[]));
const bad=new Map;let axisBad=0;
function scan(L,U,next){
 if(L.length===7){
  const axial=vs(5).some(i=>L.every(x=>!(U&(1<<(x^1<<i)))));
  if(axial)return;
  axisBad++;
  let one=false;
  for(const G of edge){
   let c=0;for(const e of G)if((U&e)===e&&++c===2)break;
   if(!c)return;
   if(c===1)one=true;
  }
  if(!one)throw Error('no five-mark witness');
  bad.set(U,L);
  return;
 }
 for(let x=next;x<=32-(7-L.length);x++)scan([...L,x],U|1<<x,x+1);
}
scan([],0,0);
if(axisBad!==155232||bad.size!==1312)throw Error('scan');
const perm=a=>a.length?a.flatMap((v,i)=>perm(a.filter((_,j)=>i!==j)).map(b=>[v,...b])):[[]];
const maps=perm(vs(5)).map(p=>vs(32).map(x=>p.reduce((s,k,i)=>s|((x>>i&1)<<k),0)));
const isolated=[], orbitSizes=[], nodes=[];
for(const [U,L] of bad){
 const orbit=new Set(maps.flatMap(p=>vs(32).map(t=>mask(L.map(x=>p[x^t])))));
 isolated.push(L);orbitSizes.push(orbit.size);
 for(const W of orbit)if(!bad.delete(W))throw Error('orbit not invariant');
}
// Exact seven-or-more-mark feasibility, with the first suffix fixed to 0 by a global XOR.
for(const S of isolated){
 const X=vs(32).filter(x=>!S.includes(x));
 const N=X.map(x=>X.flatMap((y,i)=>pop(x^y)===1?[i]:[]));
 const D=X.map(x=>X.flatMap((y,i)=>pop(x^y)===2?[i]:[]));
 const A=new Int8Array(25).fill(-1),occ=new Int8Array(25);
 let visits=0;
 function walk(P,depth,c){
  visits++;if(depth===25)return true;
  let v=-1,min=9,score=-1;
  for(let i=0;i<25;i++)if(A[i]<0){
   const l=pop(P[i]),s=N[i].length*2+D[i].length;
   if(l<min||l===min&&s>score){v=i;min=l;score=s;}
  }
  if(min===0)return false;
  const candidates=vs(8).map(j=>[j,N[v].filter(w=>A[w]===j).length])
   .filter(([j,num])=>(P[v]>>j&1)&&num<=1&&c+num<=9).sort((a,b)=>a[1]-b[1]);
  for(const [j,num] of candidates){
   const mate=num?N[v].find(w=>A[w]===j):-1;
   if(num&&occ[mate])continue;
   const Q=P.slice();let ok=true;
   let allowed=0;for(const k of vs(8))if(pop(j^k)>=2||(!num&&k===j))allowed|=1<<k;
   for(const w of N[v])if(A[w]<0&&!(Q[w]&=allowed))ok=false;
   for(const w of D[v])if(A[w]<0&&!(Q[w]&=~(1<<j)))ok=false;
   if(num)for(const w of N[mate])if(w!==v&&A[w]<0&&!(Q[w]&=~(1<<j)))ok=false;
   if(!ok)continue;
   A[v]=j;occ[v]=num;if(num)occ[mate]=1;
   if(walk(Q,depth+1,c+num))return true;
   A[v]=-1;occ[v]=0;if(num)occ[mate]=0;
  }
  return false;
 }
 const P=new Uint8Array(25).fill(255);P[0]=1;
 if(walk(P,0,0))throw Error('unexpected seven-mark witness');
 nodes.push(visits);
}
if(orbitSizes.join()!=='320,320,160,160,32,320'||nodes.join()!=='8405,8651,9299,9543,10631,10923')throw Error('orbit replay');
~~~
