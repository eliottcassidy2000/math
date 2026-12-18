# Six punctures in the systematic five-cube: exactly four eight-mark orbits

**FINITE-EXACT.** Use five information bits and three named appended bits. Delete six words from the information cube and lift all remaining 26 words once to a legal eight-cube packing. The [five-puncture theorem](https://github.com/eliottcassidy2000/absolute-shtuka/blob/146a7e9597fa8a1f8aa08ae6635cb688a9dcd457/sources/littlewood-split-witt-systematic-cube-puncture-frontier.md) gives one mark per omission through five. At six this can fail: **exactly 5,280 six-sets**, in four Q5-isometry orbits, admit eight marks. Eight is the upper bound from the [coupled 26-center frontier](https://github.com/eliottcassidy2000/math/blob/d50c30b188c5c04c12248022fdb305deccbb2bd4/research/split-witt-eight-cube-coupled-mark-frontier.md).

| Omitted words, one representative (decimal masks) | Number of omission sets in orbit | Named 8-mark lifts of each set |
|---|---:|---:|
| 3,13,16,21,25,30 | 960 | 768 |
| 2,12,17,20,25,30 | 1,920 | 192 |
| 6,10,16,19,27,28 | 1,920 | 144 |
| 12,14,21,23,24,26 | 480 | 192 |

A named lift counts the assignment of all three suffix bits to the 26 retained inputs, not its orbit and not a permutation of the 26 centers. The classification here is only for **eight** marks. An omission set outside the table cannot attain seven either, because the number of isolated centers is even at size 26.

## Reduction to one 13-shore

Any such lifted board has exactly nine contacts. A shore of size at least 14 is completable and would cap the marks at six. Thus both shores have 13 centers. The opposite capacity of a completable 13-shore is at most three, and the cap for any 13-shore is four, by the [three-hole certificate](https://github.com/eliottcassidy2000/absolute-shtuka/blob/36d5615f56e95e8c394ba7b9321769e746562612/sources/split-witt-eight-cube-three-hole-mark-surplus.md). Since the nine contacts leave four holes on each side, both shores are noncompletable. Normalize the even one to contain 0 and 15 using a distance-four pair. Of the resulting shores, the 420 with hole capacity at least four form a single orbit, with representative
`
 A=(0,15,51,60,85,90,102,150,153,165,195,232,255).
`
The replay checks the ordinary 13-shore census restricted to capacity four and exhausts this orbit using preimages of the pair (0,15). The stabilizer has order 192, so the total number of physical even shores of this type is 128·8!/192=26,880.

For fixed A, enumerate four mutually compatible odd holes. There are 480 possibilities. Complete them by nine compatible odd nonholes. There are 1,152 resulting opposite shores B. Each has nine contacts by the matching lemma, and exactly four hole centers, so none is counted with a second hole 4-set. For each A∪B, try all 56 choices of three discarded coordinates. It is a graph over the remaining coordinates exactly when the projection is injective. There are 3,072 such decorated opposite shores. Their projected omission sets reduce to the four orbits in the table; the respective decorated counts for fixed A are 1,536, 768, 576, 192.

For example take the published B=(21,38,41,67,76,112,127,138,179,188,214,217,229), and omit coordinates 0,1,2. Its remaining coordinates are injective and give the first omitted set in the table. This is a direct witness that six punctures can give more than six marks without another suffix bit.

## Exact lift counts for fixed coordinate roles

For each omission orbit multiply its decorated count for A by 26,880. All discarded triples are equinumerous by coordinate permutations, so divide by 56 to fix the three suffix coordinates. Then divide by that orbit's Q5 size: all fixed-coordinate omission sets in an orbit have the same lift count because each base isometry acts on the first five coordinates alone. This gives the final column and a total of 1,474,560 lifts across those 5,280 omission sets. There is no parity factor of two to divide out: the even lifted shore is uniquely named by physical parity in any one board.

## Replay

The initial orbit-coverage routine is the anchored-pair routine of the [closed eight-cube frontier](https://github.com/eliottcassidy2000/math/blob/27034ee395303d7d3ea35781eb4c991c6c31f061/research/split-witt-eight-cube-complete-frontier-and-one-sided-extension.md). The systematic deletion test is a new filter on the actual witnesses, not a deduction from their center count.

```js
const pop=x=>{let n=0;for(;x;x&=x-1)n++;return n};
const all=Array.from({length:256},(_,x)=>x);
const E=all.filter(x=>!(pop(x)&1)), O=all.filter(x=>pop(x)&1);
const d=all.map(x=>all.map(y=>pop(x^y)));
function cliques(L,k,f,S=[]){
 if(!k){f(S);return;}
 for(let i=0;i+k<=L.length;i++){
  const x=L[i];cliques(L.slice(i+1).filter(y=>d[x][y]>=4),k-1,f,[...S,x]);
 }
}
function find(L,k){
 if(!k)return [];
 for(let i=0;i+k<=L.length;i++){
   const x=L[i],R=find(L.slice(i+1).filter(y=>d[x][y]>=4),k-1);
   if(R)return [x,...R];
 }
 return null;
}

const Astar=[0,15,51,60,85,106,150,169,195,216,228,255];
const H=A=>O.filter(x=>A.every(y=>d[x][y]>1));
const C=A=>A.slice().sort((x,y)=>x-y).join(',');
const N=all.filter(i=>i<16);
let perms=[];
function perm(S,L){
 if(!L.length){perms.push(S);return}
 for(const x of L)perm([...S,x],L.filter(y=>y!==x));
}
perm([],[0,1,2,3]);
const mods=perms.map(P=>N.map(x=>P.reduce((y,t,i)=>y+((x>>i&1)<<t),0)));
const axes=all.filter(x=>pop(x)===4);
const maps={};
for(const x of axes){
 const I=[0,1,2,3,4,5,6,7];const P=I.filter(i=>x>>i&1).concat(I.filter(i=>!(x>>i&1)));
 maps[x]=all.map(y=>P.reduce((z,t,i)=>z+((y>>t&1)<<i),0));
}
function cover(A,seen){
 const roots=new Set();
 for(let i=0;i<A.length;i++)for(let j=i+1;j<A.length;j++){
  const x=A[i]^A[j];const m=maps[x];if(!m)continue;
  for(const a of [A[i],A[j]]){
   const R=A.map(y=>m[y^a]);const s=C(R);
   if(roots.has(s))continue;roots.add(s);
   for(const u of mods)for(const v of mods)seen.add(C(R.map(x=>u[x&15]|(v[x>>4]<<4))));
  }
 }
}
const classes=[],seen=new Set();let raw=0;
cliques(E.filter(x=>d[x][0]>=4&&d[x][15]>=4),11,T=>{
 const A=[0,15,...T];if(!find(H(A),4))return;raw++;if(seen.has(C(A)))return;cover(A,seen);classes.push(A);
});
if(raw!==420||classes.length!==1||seen.size!==420)throw Error('13-shore orbit');
let results=[];
const rots=[];
for(let m=0;m<256;m++)if(pop(m)===3)rots.push(m);
for(const A of classes){let picked=new Map(),T=0;
 cliques(H(A),4,P=>{
  const C=O.filter(x=>P.every(y=>d[x][y]>=4)&&!H(A).includes(x));T++;
  cliques(C,9,Q=>{const B=[...P,...Q].sort((a,b)=>a-b);picked.set(B.join(),B);});
 });
 let data=[];for(let B of picked.values()){let W=[...A,...B];for(let m of rots)if(new Set(W.map(x=>x&~m)).size===26)data.push([B,m]);}
 results.push({A,tested:T,opposites:picked.size,systematic:data.length,data});
}
if(results.length!==1||results[0].opposites!==1152||results[0].systematic!==3072)throw Error('completion counts');
const P5=[];function rec5(a,L){if(!L.length){P5.push(Array.from({length:32},(_,x)=>a.reduce((s,t,i)=>s|((x>>i&1)<<t),0)));return;}for(const x of L)rec5([...a,x],L.filter(y=>y!==x));}
rec5([],[0,1,2,3,4]);const seen5=new Map,rep=[];
const key=x=>{let m=0;for(const v of x)m|=1<<v;return m>>>0;};
function getOrbit(a){let k=key(a);if(seen5.has(k))return seen5.get(k);let id=rep.length,orb=new Set;
 for(const p of P5)for(let t=0;t<32;t++)orb.add(key(a.map(x=>p[x]^t)));
 for(const k of orb)seen5.set(k,id);rep.push({a,orbit:orb.size,decorations:0});return id;
}
function compress(x,m){let y=0,j=0;for(let i=0;i<8;i++)if(!(m>>i&1)){y|=(x>>i&1)<<j;j++;}return y;}
for(const {A,data} of results)for(const [B,m] of data){let P=new Set([...A,...B].map(x=>compress(x,m)));
 let U=Array.from({length:32},(_,i)=>i).filter(i=>!P.has(i));rep[getOrbit(U)].decorations++;
}
if(rep.map(x=>[x.orbit,x.decorations].join(',')).join(';')!=='960,1536;1920,768;1920,576;480,192')throw Error('puncture orbit counts');
const A=[0,15,51,60,85,90,102,150,153,165,195,232,255];let count=0;
for(let a of A)for(let b of A)if(d[a][b]===4)for(let u of mods)for(let v of mods){
 let m=maps[a^b];if(A.every(x=>{let z=m[x^a];return A.includes(u[z&15]|v[z>>4]<<4);}))count++;
}
let allA=128*40320/count;
if(count!==192||allA!==26880)throw Error('stabilizer');
console.log(rep.map(x=>({...x,fiber:x.decorations*allA/56/x.orbit})));
```

Only the eight-cube boundary with six omitted information words is classified. This does not settle the corresponding higher-dimensional systematic puncture problem or arithmetic gluing.
