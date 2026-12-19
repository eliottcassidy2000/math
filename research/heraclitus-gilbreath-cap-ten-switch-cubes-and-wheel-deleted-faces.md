# Switch cubes and wheel-deleted faces in the cap-ten frontier

[Cauchy's four-state census](https://github.com/eliottcassidy2000/math/blob/68ec84ae085e7042678f9e9b86f14ff25314f34f/research/cauchy-gilbreath-cap-ten-all-four-state-single-site-switches.md) proves that each single-site move by four has opposite hot and cold choices. The simultaneous problem is different: attach an edge between two oriented hot cap-ten words of the same span and width if one interior site moves by four. Use the same complete 924-word catalog above 33 gaps.

The graph has exactly the following components (reflections count separately).
| Component | Count | Vertices in each | Edges in each |
|---|---:|---:|---:|
| isolated word | 144 | 1 | 0 |
| one-dimensional cube | 122 | 2 | 1 |
| square | 6 | 4 | 4 |
| four-dimensional cube | 24 | 16 | 32 |
| square × three-vertex path | 4 | 12 | 20 |
| square × (square with one leaf) | 4 | 20 | 40 |

Every component has fixed ordered slots, each either constant or binary with separation four. There are no three-dimensional cube components, but every four-dimensional cube contains such faces. In the eight non-cube components the missing corners do not fail the cap or the integer hot test: every missing corner still has apex 2 and maximum half-gap 5. Each 12-vertex component loses four corners at prime 23 alone. Each 20-vertex component loses four corners at prime 17 alone, four at 19 alone, and four at both 17 and 19. This separates the arithmetic dependency between switches from the integer dynamics.

## Simultaneous occupancy is not just repeated XOR

For each of the 24 genuine four-dimensional cubes, allow both, neither or either member of each of its four switch pairs. **All 256 configurations pass every prime endpoint test.** Exactly **99** still meet the gap cap ten: the first two pairs give 9 allowable choices and the second two 11, or vice versa (12 components of each orientation). In every cap-ten configuration the integer apex is hot exactly when **all four pairs are singly occupied**. That is an AND of four individual XORs, not their summed parity.

Without the cap hypothesis, 88 wheel-admissible configurations across those cubes remain hot despite failing that Boolean rule. Eight omit all four pairs (and have maximum half-gap 11). The other eighty omit two pairs and singly occupy the other two (half-gap cap 9 or 11). In every case the apex is 2. Thus the restriction to cap ten is essential, even with all endpoint congruences still admissible.

For a concrete cube the four pairs are (174,178), (180,184), (198,202), and (204,208); an initial one-site-per-pair offset list is
```
0,10,12,22,24,34,42,52,54,64,72,82,90,100,108,114,118,124,132,138,142,148,154,160,168,174,180,190,192,198,204,210,220,222,232
```
Deleting all eight optional labels (four of them already absent in that list) leaves a wheel-admissible half-gap-cap-11 word with apex 2. In all 256 configurations, actual prime realization still requires more than admissibility. In particular the result is not a prime-wall theorem or an optimized common adjacency fence.

## Replay

Use the JavaScript in the [complete extinction census](https://github.com/eliottcassidy2000/math/blob/532921c11a9835046c2cea2ab543c545e6780b44/research/cauchy-gilbreath-cap-ten-complete-extinction-strata.md), emitting `key` into `words` just before updating `tally[n]`. Append the following. Vertices are named offset sets; ordered slots recover the binary coordinates and determine adjacency. The census distinguishes cylinder-like Cartesian factors from arithmetic missing faces.

~~~js
const pts=w=>{const s=[0];for(const x of w)s.push(s.at(-1)+2*Number(x));return s;};
const A=new Map(words.map(w=>[String(pts(w)),pts(w)]));
const G=new Map(Array.from(A.keys(),k=>[k,[]]));
const edges=new Set();
for(const [k,x] of A)for(let i=1;i<x.length-1;i++) {
 for(const d of [-4,4]){
  const y=x.slice();y[i]+=d;if(y[i]<=x[i-1]||y[i]>=x[i+1])continue;
  const j=String(y);if(A.has(j))G.get(k).push([j,i]);
 }
}
const comps=[], seen=new Set();
for(const [k,x] of A)if(!seen.has(k)){
 const T=[k],D=new Set();seen.add(k);let e=0,inds=new Set(),lens=new Set();
 for(let i=0;i<T.length;i++){
  const v=T[i];for(const [w,j] of G.get(v)){inds.add(j);e++;if(!seen.has(w)){seen.add(w);T.push(w);}}
 }
 const pairs=[];
 for(let j=0;j<x.length;j++) {
  const vals=[...new Set(T.map(v=>A.get(v)[j]))].sort((a,b)=>a-b);
  if(vals.length>1)pairs.push([j,vals]);
 }
 comps.push({T,e:e/2,pairs,l:x.length-1});
}
const stats={},cube={},bad=[];
for(const {T,e,pairs,l} of comps){
 const tag=[T.length,e,pairs.length];stats[tag]=(stats[tag]??0)+1;
 if(pairs.every(([i,v])=>v.length===2)&&T.length===2**pairs.length)cube[pairs.length]=(cube[pairs.length]??0)+1;
 else bad.push({T,e,pairs,l});
}

if(A.size!==924||JSON.stringify(stats)!=='{"16,32,4":24,"12,20,4":4,"20,40,5":4,"4,4,2":6,"2,1,1":122,"1,0,0":144}')throw Error("component counts");
const P=[2,3,5,7,11,13,17,19,23,29,31,37,41,43,47,53];
const wheel=X=>P.filter(p=>new Set(X.map(x=>x%p)).size===p);
const dyn=X=>{
 let g=X.slice(1).map((x,i)=>(x-X[i])/2),cap=Math.max(...g);
 while(g.length>1)g=g.slice(1).map((x,i)=>Math.abs(x-g[i]));
 return [cap,g[0]];
};
const badCounts={}, tallies={};let extra=0;
for(const C of comps){
 const {T,pairs}=C,n=pairs.length;
 if(!pairs.every(([,v])=>v.length===2))throw Error("slot capacity");
 const b=A.get(T[0]), inds=new Set(pairs.map(([i])=>i));
 if(n===4&&T.length===16){
  const core=b.filter((_,i)=>!inds.has(i)), L=new Set(),R=new Set();let cnt=0;
  for(let s=0;s<256;s++){
   const X=[...core];let single=0;
   for(let i=0;i<4;i++){
    const d=(s>>(2*i))&3;single+=+(d===1||d===2);
    for(let j=0;j<2;j++)if(d>>j&1)X.push(pairs[i][1][j]);
   }
   X.sort((x,y)=>x-y);if(wheel(X).length)throw Error("wheel");
   const [cap,h]=dyn(X);
   if(cap<=5){cnt++;L.add(s&15);R.add(s>>4);if((h>1)!==(single===4))throw Error("cap ten AND");}
   else if(h>1){if(h!==2)throw Error("outside cap apex");extra++;}
  }
  if(cnt!==99||L.size*R.size!==99)throw Error("cap product");
  const k=[L.size,R.size];tallies[k]=(tallies[k]??0)+1;
 }
 if(T.length!==12&&T.length!==20)continue;
 const live=new Set(T);let missing=[];
 for(let s=0;s<2**n;s++){
  const X=b.slice();for(let i=0;i<n;i++)X[pairs[i][0]]=pairs[i][1][(s>>i)&1];
  if(live.has(String(X)))continue;missing.push(s);
  const [cap,h]=dyn(X);if(cap!==5||h!==2)throw Error("not arithmetic-only");
  const k=[T.length,wheel(X).join("/")];badCounts[k]=(badCounts[k]??0)+1;
 }
 const free=Array.from({length:n},(_,i)=>i).filter(i=>
   missing.every(s=>missing.includes(s^(1<<i))));
 if(free.length!==2)throw Error("product factor");
 const essential=Array.from({length:n},(_,i)=>i).filter(i=>!free.includes(i));
 const reduced=[...new Set(T.map(k=>essential.reduce((m,i,j)=>m+(+(A.get(k)[pairs[i][0]]===pairs[i][1][1])<<j),0)))];
 const deg=reduced.map(x=>essential.filter((_,j)=>reduced.includes(x^(1<<j))).length).sort((x,y)=>x-y).join();
 if(deg!==(T.length===12?"1,1,2":"1,2,2,2,3"))throw Error("noncube factor");
}
console.log({stats,badCounts,tallies,extra});
if(badCounts["12,23"]!==16||badCounts["20,17"]!==16||badCounts["20,19"]!==16||
   badCounts["20,17/19"]!==16||extra!==88||tallies["9,11"]!==12||tallies["11,9"]!==12)throw Error("audit");
~~~
