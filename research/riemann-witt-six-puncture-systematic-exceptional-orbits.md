# The first six-puncture systematic exception: exactly four eight-mark deletion shapes

The [five-puncture theorem](https://github.com/eliottcassidy2000/absolute-shtuka/blob/146a7e9597fa8a1f8aa08ae6635cb688a9dcd457/sources/littlewood-split-witt-systematic-cube-puncture-frontier.md) stops at six for a real reason. Delete six words from Q5 and append three bits systematically to the other 26 words. The maximum possible number of isolated marks is **eight**, attained on exactly **5,280 labelled deletion sets in four cube-isometry orbits**. Their representatives and labelled orbit sizes (binary words written as integers) are:
```
3 13 16 21 25 30  :  960
2 12 17 20 25 30  :  1920
6 10 16 19 27 28  :  1920
12 14 21 23 24 26  :  480
```
All other deletion sets allow at most six marks: eight is the ambient bound, and isolated marks have the same parity as the center count. This note does not claim that six is attained for every remaining set.

## Exact finite reduction

The [coupled eight-cube frontier](https://github.com/eliottcassidy2000/math/blob/d50c30b188c5c04c12248022fdb305deccbb2bd4/research/split-witt-eight-cube-coupled-mark-frontier.md) bounds the 26-center mark count by eight. To attain it, both shores must be noncompletable 13-center faces (otherwise the completed shore bounds the total at six). The [three-hole census](https://github.com/eliottcassidy2000/absolute-shtuka/blob/36d5615f56e95e8c394ba7b9321769e746562612/sources/split-witt-eight-cube-three-hole-mark-surplus.md) gives 420 such normalized shores, and bounds either shore's opposite independent holes by four. The replay below verifies all 420 belong to one coordinate-isometry orbit. Fix its representative A; choose a distance-four set of four odd holes and extend it by nine additional odd centers. Exactly 1,152 opposite shores result. The nine new centers must lie outside the hole set, since a fifth compatible hole is impossible. This yields precisely all (26,8) boards after fixing one normalized shore.

For each such board, project away any three coordinates and keep the projection only if all 26 words remain distinct. Permuting the retained coordinates merely changes the Q5 isometry class. This gives the displayed four orbits. The first three patterns admit an explicit lift using the **same** board with three different choices of erased coordinates. Here are witnesses for all four:
```
[{"om":[3,13,16,21,25,30],"A":[0,15,51,60,85,90,102,150,153,165,195,232,255],"B":[41,76,112,138,21,38,67,127,179,188,214,217,229],"omit":[0,1,2]},{"om":[2,12,17,20,25,30],"A":[0,15,51,60,85,90,102,150,153,165,195,232,255],"B":[41,76,112,138,21,38,67,127,179,188,214,217,229],"omit":[0,1,3]},{"om":[6,10,16,19,27,28],"A":[0,15,51,60,85,90,102,150,153,165,195,232,255],"B":[41,76,112,138,21,38,67,127,179,188,214,217,229],"omit":[0,1,5]},{"om":[12,14,21,23,24,26],"A":[0,15,51,60,85,90,102,150,153,165,195,232,255],"B":[41,76,138,241,16,31,38,67,122,133,188,214,239],"omit":[0,2,3]}]
```

## Standalone replay

```js
const pop=x=>{let r=0;for(;x;x&=x-1)r++;return r};
const V=Array.from({length:256},(_,i)=>i),E=V.filter(x=>!(pop(x)&1)),O=V.filter(x=>pop(x)&1);
const D=V.map(x=>V.map(y=>pop(x^y)));
function walk(L,k,f,S=[]){if(!k){f(S);return;}for(let i=0;i+k<=L.length;i++)walk(L.slice(i+1).filter(y=>D[L[i]][y]>=4),k-1,f,[...S,L[i]]);}
function find(L,k){if(!k)return true;for(let i=0;i+k<=L.length;i++)if(find(L.slice(i+1).filter(y=>D[L[i]][y]>=4),k-1))return true;return false;}
const perm=a=>a.length?a.flatMap((v,i)=>perm(a.filter((_,j)=>i!==j)).map(t=>[v,...t])):[[]];
const map=P=>Array.from({length:1<<P.length},(_,x)=>P.reduce((s,i,j)=>s|((x>>i&1)<<j),0));
const coords=[0,1,2,3,4,5,6,7],M=perm([0,1,2,3]).map(map),maps={};
const C=L=>L.slice().sort((x,y)=>x-y).join(",");
for(let x of E)if(pop(x)===4)maps[x]=map(coords.filter(i=>x>>i&1).concat(coords.filter(i=>!(x>>i&1))));
const A=[0,15,51,60,85,90,102,150,153,165,195,232,255], seen=new Set, roots=new Set;
for(const a of A)for(const b of A)if(D[a][b]===4){
 const R=A.map(v=>maps[a^b][v^a]),z=C(R);if(roots.has(z))continue;roots.add(z);
 for(let u of M)for(let v of M)seen.add(C(R.map(x=>u[x&15]|(v[x>>4]<<4))));
}
let ex=0;
walk(E.filter(x=>D[x][0]>=4&&D[x][15]>=4),11,S=>{
 const T=[0,15,...S];if(find(E.filter(x=>T.every(y=>D[x][y]>=4)),3))return;
 ex++;if(!seen.has(C(T)))throw Error("another exceptional shore");
});
if(ex!==420||seen.size!==420)throw Error("exceptional shore count");
const proj=[];
for(let i=0;i<8;i++)for(let j=i+1;j<8;j++)for(let k=j+1;k<8;k++)proj.push(map(coords.filter(v=>v!==i&&v!==j&&v!==k).concat([i,j,k])));
const h=O.filter(x=>A.every(a=>D[x][a]>1)),W=V.slice(0,32),mm=perm(W.slice(0,5)).map(map);
const orbits=new Map,cache=new Map;
function orbitKey(L){
 const z=C(L);if(cache.has(z))return cache.get(z);
 let k=null;for(let x of L)for(let p of mm){const z=C(L.map(y=>p[x^y]));if(k===null||z<k)k=z;}
 cache.set(z,k);return k;
}
let banks=0,searches=0;
walk(h,4,P=>{searches++;
 walk(O.filter(x=>!h.includes(x)&&P.every(y=>D[x][y]>=4)),9,T=>{
  banks++;
  for(let p of proj){const R=new Set([...A,...P,...T].map(x=>p[x]&31));
   if(R.size===26){const L=W.filter(x=>!R.has(x)),k=orbitKey(L);orbits.set(k,L);}
  }
 });
});
if(banks!==1152||searches!==480||orbits.size!==4)throw Error("glue census");
const sizes=[...orbits.values()].map(L=>new Set(mm.flatMap(p=>W.map(t=>C(L.map(x=>p[x]^t))))).size).sort((a,b)=>a-b);
if(String(sizes)!=="480,960,1920,1920")throw Error("orbit census");
```
The coordinate deletion is systematic, not an arbitrary map to 26 chosen addresses. This separates a real six-puncture failure from the unrestricted eight-cube packing result.
