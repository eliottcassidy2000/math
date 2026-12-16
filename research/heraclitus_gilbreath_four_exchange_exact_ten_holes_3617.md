# Four genuine exchanges leave exactly ten holes at 3617

At the width-eight transversal wheel modulo 3617, remove four tiles from a reference coset and insert four distinct tiles outside that coset. The exact minimum is **ten uncovered cells**, with **one ordered deletion/insertion template up to simultaneous multiplication**:
```
delete {7,10,112,160};  insert {5,14,80,224}.
```
Thus at 3617 an eight-site prefix cannot repair any genuine four-tile exchange even when the eight extra sites can be placed freely. This extends [Nemenyi's three-exchange classification](https://github.com/eliottcassidy2000/math/blob/bca06b11ffcff005336f690732355a0f048a690b/research/gilbreath-width8-three-exchange-nine-hole-classification.md). It is a finite wheel result, not a statement about consecutive primes. The ten-hole example transfers more widely than the exact lower bound.

## Transfer of the witness

Write a,b,c,d for the eighth-power colors of 2,3,5,7 respectively. Transversality of 1,…,8 implies a is 2 or 6, and c,d are the two odd colors other than b and b+a. Those two remaining colors differ by ±a. If d=c+a, the four deletion marks have color d; the inserted marks have colors c or d+a and are outside that coset. If c=d+a, reverse the exchange: the four new deletion marks then have color c, and the inserted marks have colors d or c+a. This covers all sixteen palettes without a case-by-case search.

The integer tile unions each contain 32 distinct sites and share 22. In the displayed direction the ten holes are {7,21,49,50,60,336,784,800,960,1280}. For any transversal prime above 224 all eight marks remain distinct and the old union remains a disjoint set of 32 sites, so the 22 integer contacts cannot be lost on reduction. Thus there is an exchange with **at most** ten holes for every such prime. For primes above 1792 every integer site lies below the prime, so this template itself leaves exactly ten holes. This alone does not exclude a better template at another prime.

## Exhaustive lower bound at 3617

Use base-3 discrete logs modulo 3616: the eight tile offsets are 0,18,1,36,2085,19,2055,54. Shift the reference coset to log color zero. In the old-mark graph, connect two marks whenever a foreign tile meets both old tiles. Its edge differences lie in the nonzero multiples of eight of (E−E)−(E−E), with E the eight offsets. Use the full potential edge set, even when an edge only arises from a reference rather than foreign tile. Every true connected component remains inside a potential connected component. Generate connected shapes by starting at 0 and adjoining a potential neighbor, canonicalizing against all translations with one old mark at 0. There are 23 pairs, 785 triples and 30,911 quadruples. A touching foreign tile has a log equal to an old site minus an offset; encode its exact coverage by a bit mask. We seek the largest union of at most the indicated number of touching tiles.

The computed largest cover by j=0,1,2,3,4 foreign tiles on each component size is:
```
size 1:   0  4  6  7  8
size 2:   0  5 10 12 14
size 3:   0  6 11 15 18
```
Across distinct potential components no foreign tile touches both. Maximizing the sum of these table entries over allocations of at most four tiles gives at most 20 on disconnected shapes: 19 for 3+1, 20 for 2+2, 18 for 2+1+1 and 16 for 1+1+1+1. For connected quadruples the census finds exactly one four-tile set covering 22 sites, and none covering more. Its log rows are [0,24,72,3568] and [54,3586,42,3598]. Multiplication by 10 in field coordinates gives the displayed witness. A non-touching foreign tile cannot give a missed equality: fill the unused position with any additional touching foreign tile. The resulting four touching tiles would then have to be the unique equality set. But removal of any tile from that set leaves only 16 or 17 covered sites. This also addresses degeneracy from useless moves.

## Replay

All counts are exact finite arithmetic. The DFS orders the masks by decreasing cardinality. If the current union plus the cardinalities of the next possible masks cannot reach the incumbent, later masks cannot either. The connected-quadruple search retains ties. The subgroup log computation checks the explicit tile offsets and both equality sets.
```js
function census(){
const N=3616,m=x=>(x%N+N)%N,E=[0,18,1,36,2085,19,2055,54];const C=[...new Set(E.flatMap(x=>E.map(y=>m(x-y))))];const D=[...new Set(C.flatMap(x=>C.map(y=>m(x-y))))].filter(x=>x&&x%8===0);
function cmp(a,b){for(let i=0;i<a.length;i++)if(a[i]!==b[i])return a[i]-b[i];return 0;}
const canon=L=>L.map(x=>L.map(y=>m(y-x)).sort((a,b)=>a-b)).sort(cmp)[0];
const shapes=[[],[[0]]];for(let i=2;i<=4;i++){const t=new Map();for(const L of shapes[i-1])for(const x of L)for(const d of D){const y=m(x+d);if(!L.includes(y)){const p=canon(L.concat(y));t.set(p.join(),p);}}shapes.push([...t.values()]);}
const pc=x=>{x-=(x>>>1)&0x55555555;x=(x&0x33333333)+((x>>>2)&0x33333333);return (((x+(x>>>4))&0x0f0f0f0f)*0x01010101)>>>24;};
function masks(L){
 const Y=L.flatMap(x=>E.map(y=>m(x+y))), M=new Map();
 if(new Set(Y).size!==Y.length)throw Error('Old tiles overlap');
 for(let i=0;i<Y.length;i++)for(const j of E){const x=m(Y[i]-j);if(x%8)M.set(x,(M.get(x)??0)|(1<<i));}
 const A=[...M].map(([x,a])=>[x,a,pc(a)]).sort((a,b)=>b[2]-a[2]||a[0]-b[0]);
 return {Y,A};
}
const best=Array.from({length:5},()=>new Int16Array(5));
const rows=Array.from({length:5},()=>[]);
const equality=[];
for(let i=1;i<=4;i++)for(const L of shapes[i]){
 const {Y,A}=masks(L),lim=i===4?4:4;
 function dfs(j,k,b,chosen){
  const z=pc(b);
  if(k===0){
   const l=chosen.length;
   if(i===4&&l===4&&(z>best[i][l]||z===best[i][l])){if(z>best[i][l])equality.length=0;equality.push([L,chosen]);}
   if(z>best[i][l]){best[i][l]=z;rows[i][l]=[L,chosen];}
   return;
  }
  for(let a=j;a<=A.length-k;a++){
   let upper=z;for(let p=0;p<k;p++)upper+=A[a+p][2];
   const th=i===4&&chosen.length+k===4?Math.max(20,best[i][4]):best[i][chosen.length+k]+1;
   if(upper<th)break;
   dfs(a+1,k-1,b|A[a][1],chosen.concat(A[a][0]));
  }
 }
 for(let j=1;j<=lim;j++)if(i<4||j===4)dfs(0,j,0,[]);
}
return {sizes:shapes.map(x=>x.length),best:best.map(a=>[...a]),rows,equality:equality.length,samples:equality.slice(0,40)};}
const r=census();
if(r.sizes.join()!=='0,1,23,785,30911'||r.best.slice(1).map(x=>x.join()).join(';')!=='0,4,6,7,8;0,5,10,12,14;0,6,11,15,18;0,0,0,0,22'||
 r.equality!==1||JSON.stringify(r.samples)!=='[[[0,24,72,3568],[54,3586,42,3598]]]')throw Error(JSON.stringify(r));
const p=3617,N=p-1,E=[0,18,1,36,2085,19,2055,54],A=[];
for(let i=0,a=1;i<N;i++,a=a*3%p)A.push(a);
if(new Set(A).size!==N||E.map(x=>A[x]).join()!=='1,2,3,4,5,6,7,8')throw Error('logs');
const [Q,L]=r.samples[0], old=Q.flatMap(x=>E.map(y=>(x+y)%N));
const cover=X=>{const t=new Set(X.flatMap(x=>E.map(y=>(x+y)%N)));return old.filter(x=>t.has(x)).length;};
if(L.map(a=>cover(L.filter(b=>a!==b))).join()!=='16,16,17,17')throw Error('unused moves');
const res=V=>V.map(v=>10*A[v]%p).sort((a,b)=>a-b).join();
if(res(Q)!=='7,10,112,160'||res(L)!=='5,14,80,224')throw Error('witness');
console.log(r);
```
