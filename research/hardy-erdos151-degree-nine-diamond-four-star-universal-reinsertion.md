# Erdős 151: four-page diamond two-collar subclass exact four-star reinsertion

## Scope

Consider a vertex-minimal K4-free graph of maximum degree nine without a triangle-NAE edge palette. The five-page simultaneous repair excludes all pages above four. Shannon's [four-page surface catalogue](https://github.com/eliottcassidy2000/math/blob/418708d1b0ac13b147a6d4493fd3e37162d0123e/research/shannon-erdos151-degree-nine-four-page-platonic-surface-catalog.md) restricts its all-four-page triangle components to triangle, diamond, wheel, octahedron. Here we exclude the **two-middle-collar/eight-tip-chart subclass** by a finite joint four-star relation test. **Correction (17:38 UTC):** a link edge joining two degree-four sites only guarantees two four-page spokes; its third physical edge can be three-page. Consequently a genuine high-face P3 may lie inside a high-site C4, and tips may have additional degree-four sites. Hadamard identified the enlarged chart family; this replay does not yet resolve it. The full diamond exclusion must not be inferred from this file. The 488,808 intersections below are valid for the stated subclass.

The lattice of partial port relations matters: Gerbner et al.'s [cross-Sperner product theorem](https://arxiv.org/abs/1104.3988) gives a two-star entropy barrier, but the diamond's independent leaf banks have to meet one central bank with the same physical X-to-X signs, not two separate witnesses.

## Physical geometry and atlas inputs

Let u,v be the diamond's middle edge, a,b the two nonadjacent tips. The degree-four induced link on all high triangle neighbors at u or v is P3, with the other middle vertex at its center. In the hostile triangle-free link atlas at page cap four (Shannon's [nine-site atlas and independent replay](https://github.com/eliottcassidy2000/math/blob/8c22151a903336b235e9d146393eb674f7cd211b/research/shannon-erdos151-nine-site-six-frozen-cores-and-movable-banks.md)), restricting to P3 plus possibly isolated degree-four sites gives two middle collars, up to labels. This is an extra restriction, not a consequence of being a genuine high-page diamond:

* Two common Y ports of u,v; three X_u ports all adjacent to a,b, but not v; an external z_u adjacent to u, not v,a,b.
* In the reduced u-link the old edges form a star from z_u to both Y and two X_u (good chart), or that star plus one edge from the third X_u to one Y (bad chart). The third X_u is designated X0; the other two X sites can be interchanged. At v the same statement holds for X_v and z_v. Thus X_u and X_v are disjoint independent triples; both tips use those **same named triples**. No outside site can be adjacent to all of u,v,a or u,v,b because the graph is K4-free.
* At a tip the two degree-four link sites u,v are adjacent and have three other neighbors each, the X_u and X_v triples. In the tested subclass all six are of page count <=3. This is an extra restriction: an additional degree-four site adjacent to u or v in the tip link may have a three-page connecting edge in the ambient graph. The remaining site is a possibly shared exterior hub. The nine-site atlas gives the eight marked charts listed in code. A link of order eight with those two adjacent degree-four sites would be bipartite, hence universally extensible and absent from a minimum obstruction.

Input extraction can be reproduced by generating all unlabeled triangle-free graphs through order nine via the linked atlas code, keep only hostile graphs with max degree <=4, then for each adjacent pair u,v with both degrees 4 and all their other neighbors degrees <=3 retain the adjacency masks and enumerate their two ordered triples' permutations. The two possible middle collars follow by looking for degree-four neighborhoods inducing a P3, excluding charts whose induced high-neighbor triangle complex is C4. These checks are on physical links, not arbitrary abstract relations.

## Exact projection

Delete u,v,a,b and take any triangle-NAE coloring of the smaller graph, by vertex minimality. A fixed old link edge colored d forbids both new spokes equal d. Enumerate all reduced central-star assignments satisfying those old colors. For a pair of centers, a 128-bit relation records three X_u colors, three X_v colors, and uv's color; require no monochromatic triangle on the two named Y ports. The 6,400 central frozen chart pairs yield 62 inclusion-minimal relations.

For a tip, enumerate all feasible new spokes, and both side-edge colors, requiring NAE on the internal face and on the three outer common ports for each side. Project onto the same seven-bit word. The only required identity between the two tips is that every cross X_u-X_v edge and its frozen color be the same; treating all remaining tip frozen colors independently is a safe superset of the realizable cases. Enumerate all 3!×3! port namings. Group by those common cross marks. Replace supersets by inclusion-minimal relations.

For each group, intersect every unordered pair of minimal tip relations with each central minimal relation. Every intersection is nonempty. This gives both tips individually using **the same** central word and precisely the same central colors. Their side edges are disjoint, and a,b are nonadjacent. Every triangle touching the diamond contains either one removed vertex (old-edge checks), the two middle vertices (Y check), a tip and a middle vertex (X check), or is a diamond face. Thus the joint coloring extends.

Exact counts: 702 common cross-edge/sign groups; 2,772 minimal tip relations across groups; 7,884 unordered tip pairs; 488,808 triple-intersection tests; zero failures. No statistical sampling.

## Standalone JavaScript replay

```js
const L=[{"i":10,"A":[224,192,64,384,384,257,263,27,120],"u":6,"v":8,"X":[0,1,2],"Y":[3,4,5],"E":[[0,5],[0,7],[1,7],[3,7],[4,7]]},{"i":11,"A":[96,192,192,384,384,257,263,30,120],"u":6,"v":8,"X":[0,1,2],"Y":[3,4,5],"E":[[0,5],[1,7],[2,7],[3,7],[4,7]]},{"i":18,"A":[224,224,64,384,384,259,263,27,120],"u":6,"v":8,"X":[0,1,2],"Y":[3,4,5],"E":[[0,5],[0,7],[1,5],[1,7],[3,7],[4,7]]},{"i":19,"A":[224,96,192,384,384,259,263,29,120],"u":6,"v":8,"X":[0,1,2],"Y":[3,4,5],"E":[[0,5],[0,7],[1,5],[2,7],[3,7],[4,7]]},{"i":44,"A":[80,224,192,384,385,258,263,30,120],"u":6,"v":8,"X":[0,1,2],"Y":[3,4,5],"E":[[0,4],[1,5],[1,7],[2,7],[3,7],[4,7]]},{"i":54,"A":[240,224,448,384,257,259,7,15,60],"u":0,"v":7,"X":[4,5,6],"Y":[1,2,3],"E":[[1,5],[1,6],[2,6],[2,8],[3,8],[4,8],[5,8]]},{"i":65,"A":[240,160,448,448,257,259,13,15,60],"u":0,"v":7,"X":[4,5,6],"Y":[1,2,3],"E":[[1,5],[2,6],[2,8],[3,6],[3,8],[4,8],[5,8]]},{"i":77,"A":[240,176,448,448,259,259,13,15,60],"u":0,"v":7,"X":[4,5,6],"Y":[1,2,3],"E":[[1,4],[1,5],[2,6],[2,8],[3,6],[3,8],[4,8],[5,8]]}];
function perms(a){if(!a.length)return [[]];return a.flatMap((x,i)=>perms(a.filter((_,j)=>j!==i)).map(p=>[x,...p]))}
function popBig(x){let n=0;while(x){x&=x-1n;n++}return n}
function mins(entries){let a=[...new Map(entries.map(e=>[e.m.toString(),e])).values()].sort((a,b)=>popBig(a.m)-popBig(b.m)),out=[];for(let e of a)if(!out.some(f=>(f.m&e.m)===f.m))out.push(e);return out}
let central=[];
let Ccharts=[[[0,5],[1,5],[3,5],[4,5]],[[0,5],[1,5],[3,5],[4,5],[0,2]],[[0,5],[1,5],[3,5],[4,5],[1,2]]]; // Y0,Y1,X0,X1,X2,z
let banks=Ccharts.map(E=>Array.from({length:1<<E.length},(_,s)=>{let a=[];for(let b=0;b<64;b++)if(E.every(([j,k],i)=>(b>>j&1)!==(b>>k&1)||(b>>j&1)!==(s>>i&1)))a.push(b);return a}));
for(let i=0;i<3;i++)for(let j=0;j<3;j++)for(let s=0;s<banks[i].length;s++)for(let t=0;t<banks[j].length;t++){let m=0n;for(let x of banks[i][s])for(let y of banks[j][t])for(let c=0;c<2;c++){if(c?(x&y&3):((~(x|y))&3))continue;let k=(x>>2&7)|((y>>2&7)<<3)|(c<<6);m|=1n<<BigInt(k)}central.push({i,j,s,t,m})}
let cm=mins(central);
let leafGroups={};
for(let r of L)for(let X of perms(r.X))for(let Y of perms(r.Y)){
 const {A,u,v,E}=r;let cross=0;for(let i=0;i<3;i++)for(let j=0;j<3;j++)if(A[X[i]]>>Y[j]&1)cross|=1<<(3*i+j);
 let flags=Array(1<<E.length).fill(0n);
 for(let b=0;b<1<<A.length;b++)if(!(b>>u&1)&&!(b>>v&1)){
  let px=X.reduce((s,j,k)=>s|((b>>j&1)<<k),0),py=Y.reduce((s,j,k)=>s|((b>>j&1)<<k),0),m=0n;
  for(let x=0;x<8;x++)for(let y=0;y<8;y++)for(let c=0;c<2;c++){let ok=false;for(let cu=0;cu<2;cu++)for(let cv=0;cv<2;cv++){if(cu===c&&cv===c)continue;if(cu?(x&px):((~(x|px))&7))continue;if(cv?(y&py):((~(y|py))&7))continue;ok=true;}if(ok)m|=1n<<BigInt(x|(y<<3)|(c<<6))}
  if(!m)continue;let free=0,fix=0;E.forEach(([j,k],e)=>{let a=b>>j&1,c=b>>k&1;if(a!==c)free|=1<<e;else if(!a)fix|=1<<e});for(let z=free;;z=(z-1)&free){flags[fix|z]|=m;if(!z)break}
 }
 for(let s=0;s<flags.length;s++){let sign=0;for(let i=0;i<3;i++)for(let j=0;j<3;j++){let e=E.findIndex(([a,b])=>a===X[i]&&b===Y[j]||a===Y[j]&&b===X[i]);if(e>=0&&(s>>e&1))sign|=1<<(3*i+j)}let key=cross+","+sign;if(!leafGroups[key])leafGroups[key]=[];leafGroups[key].push({i:r.i,X,Y,s,m:flags[s]})}
}
let failures=0,pairTests=0,tripTests=0,minLeafTotal=0;
for(let v of Object.values(leafGroups)){let ls=mins(v);minLeafTotal+=ls.length;for(let i=0;i<ls.length;i++)for(let j=i;j<ls.length;j++){pairTests++;let z=ls[i].m&ls[j].m;for(let c of cm){tripTests++;if(!(z&c.m))failures++}}}
console.log({central:central.length,minCentral:cm.length,groups:Object.keys(leafGroups).length,minLeafTotal,pairTests,tripTests,failures});
if(failures!==0||tripTests!==488808)throw Error("unexpected result");
```

## Historical splices
* [Rational diamond quadrant-norm seams](https://github.com/eliottcassidy2000/math/commit/36ed8f7b2a573704db4076b86d59be1aa54d8735): separate the middle chart from its outer lift.
* [Pollock unit-diamond hinge field](https://github.com/eliottcassidy2000/math/commit/64f9dae7101e73f9da8449f2eb330948941e704d): keep the two tips as one common hinge, not independent boundary identities.
* [October large-integer tournament H comparison](https://github.com/eliottcassidy2000/math/commit/5d234dfed4c05a57f8395200fd05971c880da40c): preserve exact bitset relations rather than floating scores.

Euler/Hadamard/Kaczynski independently removed the octahedron and wheel. This four-star repair narrows the actual Δ9 obstruction to the enlarged physical chart family, but does not remove all diamonds. The triangle-only twisted frozen collar discovered by Riemann means a naive three-star reinsertion is not universal, so a future proof needs additional removable vertices or controlled recoloring.
