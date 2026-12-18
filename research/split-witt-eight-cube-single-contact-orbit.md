# One orbit of optimal 21-center eight-cube banks, and two deletion fibers

**FINITE-EXACT.** The optimal 21-center, 19-mark banks of the [eight-cube frontier](https://github.com/eliottcassidy2000/math/blob/27034ee395303d7d3ea35781eb4c991c6c31f061/research/split-witt-eight-cube-complete-frontier-and-one-sided-extension.md) form **one orbit** under coordinate permutations and translations. Here the 19 marks are all the unmatched centers of the unique cross contact. The two ways to delete a contact endpoint produce different 20-center fully marked types: the smaller resulting shore can have size eight or nine. Their extension multiplicities are exactly eight and one, respectively.

## Reduce to the high-capacity 12-shore

By the frontier, a 21-bank with >=19 marks has exactly one contact. A 13-or-larger shore cannot supply the needed opposite holes: the two shores' individual upper sizes are 16, and sizes 13,14,15,16 have respective opposite hole-packing caps at most 4,2,1,0 from the cited frontier and its completion bounds. The 11+10 split is excluded by the one-shore test. Hence only 12+9 remains. The 12-shore must have eight opposite centers in its holes, so the earlier unique high-capacity orbit places it at
`
 A*=(0,15,51,60,85,106,150,169,195,216,228,255).
`
Among its sixteen opposite hole 8-sets, eight are terminal and eight have exactly eight extensions. Each set of eight extensions consists of **all eight neighbors of one center of A***. There are 64 labelled opposite shores for this fixed A*, and they form one orbit under its 128-element stabilizer.

## The two inverse fibers

A representative opposite shore is (25,38,76,82,97,127,133,138,176), contact (255,127).
- Delete even center 255: the surviving 11+9 code has just one possible new center yielding a one-contact 21-bank, namely 255.
- Delete odd center 127: the surviving 12+8 code has exactly eight possible new centers, the full neighbor set of 255. Its A*-normalized 8-set is one of the eight extensible sets. The eight terminal 12+8 codes form one separate A*-stabilizer orbit.

The two statements about inverse fibers follow for all deletions by transport along the parent orbit. We do not classify every 20-center code of parity type 10+10. The stabilizer of a 21-center optimal bank has size 128/64=2, so there are exactly 2^8·8!/2=5,160,960 actual center subsets in the standard coordinate cube. The 11+9 deletion image has the same size; the 12+8 deletion image is eight-to-one. This counts subsets of the fixed physical cube, not arbitrary orderings or arbitrary selected marks.

## Replay

A cube isometry preserving the larger shore has even translation. Every stabilizer sends some ordered distance-four pair of A* to (0,15), by taking its preimage. The coordinate freedom after fixing that pair is the same two 4-coordinate permutation banks used by the frontier replay. Thus the enumeration below is complete. For inverse fibers, a new word must be distance at least four from its own shore and distance one from exactly one opposite word; the existing 20 centers have no contacts.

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
function visit(A,b,c,I){
 if(I.w)return;
 I.faces++;const B=H(A),k=b-c;
 cliques(B,k,P=>{
  if(I.w)return;
  I.tests++;
  const L=O.filter(x=>P.every(y=>d[x][y]>=4)),R=find(L,c);
  if(R)I.w={A,B:[...P,...R].sort((x,y)=>x-y),P};
 });
}


const aut=[], seenMaps=new Set();
for(const a of Astar)for(const b of Astar)if(d[a][b]===4){
 const map=maps[a^b];
 // coordinate bit permutation taking a^b to 15
 for(const u of mods)for(const v of mods){
   const M=Array.from({length:8},(_,i)=>{const x=map[1<<i];return u[x&15]|(v[x>>4]<<4);});
   const key=[a,...M].join();if(seenMaps.has(key))continue;
   const f=x=>M.reduce((s,m,i)=>s^(((x^a)>>i&1)?m:0),0);
   if(Astar.every(y=>Astar.includes(f(y)))){aut.push(f);seenMaps.add(key);}
 }
}
const B9=new Map(), ext=[];
cliques(H(Astar),8,P=>{for(const b of O)if(!H(Astar).includes(b)&&P.every(x=>d[x][b]>=4)){
 const Q=[...P,b].sort((x,y)=>x-y);B9.set(C(Q),Q);
}});
const orbits=[];
for(const [s,B] of B9){
 if(orbits.some(o=>o.S.has(s)))continue;
 const S=new Set(aut.map(f=>C(B.map(f))));const b=B.find(x=>!H(Astar).includes(x)),a=Astar.find(x=>d[x][b]===1);
 orbits.push({size:S.size,S,B,contact:[a,b]});
}
if(aut.length!==128||B9.size!==64||orbits.length!==1||orbits[0].size!==64)throw Error("orbit");
function lifts(U,V){return all.filter(t=>{
 const [P,Q]=pop(t)%2?[V,U]:[U,V];
 return P.every(s=>d[s][t]>=4)&&Q.filter(s=>d[s][t]===1).length===1;
});}
const {B,contact:[a,b]}=orbits[0];
const U=Astar.filter(x=>x!==a), V=B.filter(x=>x!==b);
const X=lifts(U,B), Y=lifts(Astar,V), hist={};
cliques(H(Astar),8,P=>{const k=lifts(Astar,P).length;hist[k]=(hist[k]??0)+1;});
if(X.join()!==String(a)||Y.length!==8||!Y.every(x=>d[x][a]===1)
 ||hist[0]!==8||hist[8]!==8)throw Error("parent fibers");
const term=[];
cliques(H(Astar),8,P=>{if(!lifts(Astar,P).length)term.push(C(P));});
const checker=new Set(aut.map(f=>C(term[0].split(",").map(Number).map(f))));
if(checker.size!==8||term.some(u=>!checker.has(u)))throw Error("terminal orbit");
console.log({shoreStabilizer:aut.length,extensions:B9.size,orbits:orbits.map(({size,B,contact})=>({size,B,contact})),X,Y,hist});
```

The code uses the complete frontier and high-capacity 12-shore uniqueness as inputs, not a new large-dimensional classification. This is a finite local syndrome model, not absolute shtuka gluing.
