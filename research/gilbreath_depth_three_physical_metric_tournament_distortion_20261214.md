# Physical rewrites on the 64 chambers are not a Hamming metric in any coordinates

The [64 physical chamber graph](https://github.com/eliottcassidy2000/math/blob/348c38f9592a5e1d246af04d7e51e954cdbdbf2a/research/gilbreath_64_physical_chambers_fourier_spectrum_20261214.md) has a literal edit address in labeled four-vertex tournaments. Yet its path metric differs sharply: **the natural tournament edit metric has distortion exactly 7**, and **no isometric L¹ representation of the physical metric exists**, even with arbitrary new addresses, arbitrary dimension, and real edge weights in the representation. The obstruction is a five-chamber inequality, not just a missing edge of the original edit cube.

## Physical route metric

Use (s,j) with raw signs s∈F₂³ and j∈Z/8, seam word A,A,A,B,B,C,C,C. The address has raw signs, then the three comparison signs of B−A, C−B, and |C−B|−|B−A| for the three magnitudes A,B,C. Along the angular cycle the comparison words (first bit least significant, positive=1) are 1,3,7,6,2,0,4,5. To see the order, follow the simplex boundary A+B+C=1 from the B-vertex to C along A=0, then to A along B=0, and back along C=0. On A=0 the two internal cuts occur at B=1/2 and 1/3, on B=0 at A=1/2, and on C=0 at B=1/3 and 1/2. Interior rays from the equal-magnitude center give these same angular sectors. Raw sign crossings change one raw bit, and angular adjacencies change one comparison bit.

To measure distance from (s,j) to (t,k), let U be the set of raw bits that differ. The answer is |U| plus the shortest angular walk on C₈ from j to k visiting some seam with each label in U. Indeed every required bit must be toggled at least once at its seam. Projecting any path keeps the necessary visits, and unnecessary toggles may be dropped. Conversely insert just the wanted toggles along an optimal angular walk. The walk length has a closed minimum formula: minimize 2 times the length of a proper arc minus the distance from j to k within that arc, over all arcs containing j,k and meeting each required label; also include 8+d_(C₈)(j,k). The first formula walks to the two required ends and finishes at k; the second accounts for using the whole cycle. A walk covering every edge already uses eight steps, and its extra traversals must have odd boundary {j,k}, costing at least d_(C₈)(j,k). This route formula works unchanged for any cyclic seam word, with its cycle length in place of eight.

The all-pairs census gives physical diameter 11 and distance profile
`96,152,224,288,296,296,280,200,112,56,16`
for distances 1 through 11, on the 2,016 unordered pairs. In the original tournament cube exactly 96 edges remain physical; among the other 96 one-edit pairs, 56 take three physical steps, 24 take five, and 16 take seven. For instance, toggling raw B at angular position 0 must visit a B seam at position 3 or 4 and return, costing seven. Hamming distances ≥2 have stretch at most 11/2. Hence the distortion is exactly seven. No reweighting of these original six coordinates improves it: each coordinate appears on some physical edge, so after scaling to be nonexpanding every weight is at most one, and the same B example still costs seven physical steps.

## Five-vertex obstruction to any isometric L¹ coordinates

Encode (s,j) by 8s+j, with bits A,B,C represented by 1,2,4. Use positive vertices (1,5,13) and negative vertices (0,2). The physical distances in that order are
```
0 4 5 1 1
4 0 7 3 3
5 7 0 4 4
1 3 4 0 2
1 3 4 2 0
```
The sum within the two sign classes is 18 while the cross sum is 16. In an L¹ metric the within sum cannot exceed the cross sum. For one cut, give the five vertices weights (+1,+1,+1,−1,−1). The within-minus-cross sum is the product of the two integer cut-side weight sums, which is a(1−a)≤0. Every real L¹ distance is a nonnegative combination of such cuts on a finite set, by cutting each coordinate at all its distinct thresholds. This also gives distortion at least 9/8 even for arbitrary L¹ embeddings: after scaling to avoid contraction, within sum is at least 18 and cross sum at most 16 times distortion. As an explicit upper bound, the 64 distance-to-landmark coordinates have L¹ ratios between 24 and 64 times physical distance, by the same census. Thus unrestricted L¹ distortion lies between 9/8 and 8/3. We do not claim either bound is sharp.

This metric test is independent of the [edge expansion](https://github.com/eliottcassidy2000/math/blob/d8a6bd3679ef2d5e4b8807719fc8e6a16668e540/research/gilbreath_64_physical_chambers_exact_edge_isoperimetry_20261214.md) comparison. The tournament addresses still give a useful coordinate dictionary, but adding signs or weighting the old edits cannot turn this chamber walk into an exact Hamming process. No claim is made about actual consecutive-prime transitions between chambers.

## Exact replay

```js
function census(){
const E=[1,1,1,2,2,4,4,4],g=[1,3,7,6,2,0,4,5],N=64,G=Array.from({length:N},(_,x)=>{const j=x%8,s=x>>3;return [8*s+(j+1)%8,8*s+(j+7)%8,8*(s^E[j])+j]});
const D=G.map((_,r)=>{const a=Array(N).fill(-1),q=[r];a[r]=0;for(let i=0;i<q.length;i++)for(const y of G[q[i]])if(a[y]<0){a[y]=a[q[i]]+1;q.push(y);}return a;});
const pc=x=>x.toString(2).replaceAll('0','').length,lab=x=>8*(x>>3)+g[x%8],profile={},dist=Array(N).fill(0);
let diam=0,ratio=0,ext=null,viol=null;
for(let x=0;x<N;x++)for(let y=x+1;y<N;y++){
 const d=D[x][y],h=pc(lab(x)^lab(y));dist[d]++;(profile[h]??={})[d]=1+(profile[h][d]??0);
 if(d>diam)diam=d;if(d/h>ratio){ratio=d/h;ext=[x,y,h,d];}
}
for(let a=0;a<N&&!viol;a++)for(const b of G[a]){const W=x=>D[a][x]<D[b][x];for(let x=0;x<N&&!viol;x++)if(W(x))for(let y=x+1;y<N&&!viol;y++)if(W(y))for(let z=0;z<N;z++)if(!W(z)&&D[x][z]+D[z][y]===D[x][y]){viol={a,b,x,y,z,values:[D[x][y],D[x][z],D[z][y]]};break;}}
const ex=[1,5,13,0,2],pen=ex.map(x=>ex.map(y=>D[x][y]));
let lo=Infinity,hi=0;
for(let x=0;x<N;x++)for(let y=x+1;y<N;y++){
 const d=D.reduce((a,r)=>a+Math.abs(r[x]-r[y]),0)/D[x][y];lo=Math.min(lo,d);hi=Math.max(hi,d);
}
for(let x=0;x<N;x++)for(const y of G[x])if(pc(lab(x)^lab(y))!==1)throw Error("edge address");
return {diam,ratio,ext,viol,profile,dist:dist.slice(1,diam+1),pen,lo,hi};}
const r=census();
if(r.diam!==11||r.ratio!==7||r.lo!==24||r.hi!==64||
 JSON.stringify(r.profile[1])!=='{"1":96,"3":56,"5":24,"7":16}'||
 JSON.stringify(r.pen)!=='[[0,4,5,1,1],[4,0,7,3,3],[5,7,0,4,4],[1,3,4,0,2],[1,3,4,2,0]]')throw Error(JSON.stringify(r));
```
