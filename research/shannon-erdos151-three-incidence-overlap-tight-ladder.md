# Erdős #151: overlap-tight square clusters cannot use just three pentagon incidences

In the established fully pinched cubic module graph H (simple triangle-free), use [Kaczynski's three-incidence theorem](https://github.com/eliottcassidy2000/math/commit/c6e2b550c7ea28a0d2f3350a328fc79e33a04624) and [Lagrange's corrected mixed ledger](https://github.com/eliottcassidy2000/math/commit/1f3aafd50ead56fddac19b245b584b743ac535b2). For a square-connected cluster K let s count squares, v its vertices, i its pentagon vertex-incidences counted with multiplicity, and a=2s+2-v >=0. We prove a+i-2 >=2. Thus if H has N vertices, S squares, T pentagons, c square clusters, and Y repeated off-square pentagon membership, the exact ledger gives

    2S+5T-N = sum_K(a_K+i_K-2)+Y >= 2c+Y.

In particular N <= 2S+5T-2c. This is restricted to the fully pinched geometry, not #151 itself.

## Equality in the square volume bound forces a ladder

Since the cluster is connected by shared edges, order its squares from a spanning tree of the intersection graph. Each square after the first adds at most two vertices. If a=0, every addition adds exactly two and shares exactly the edge whose endpoints both still have degree two. After two squares the only such edges are the two end rungs of a ladder. Subsequent additions simply extend an end, and this induction includes the single-square case. The cluster K is an open ladder of s squares.

Suppose i=3. Every vertex of a pentagon in K has at least one of its two pentagon neighbors in K (degree three, two or more incident square edges). Because each touching pentagon consumes >=2 incidences, there is exactly one, meeting K in a length-two path. Its endpoints must both be degree-two ports of K. In a ladder, these lie on the end rungs. For s>=3 no two degree-two ports have distance exactly two along a simple length-two path. For s=1 the two endpoints are opposite on the square; the other length-two path creates a second pentagon with the same exterior path, contradicting i=3. Only s=2 remains, with the middle path being one rail.

## The full named collar of the double square

Label its six module vertices with rungs 01,23,45 and rails 02,24,13,35. Choose the unique pentagon 0-2-4-7-6-0. The cold end ports 1,5 have neighbors 8,9. The latter are distinct: coincidence makes a square using 1-3-5. Neither can coincide with 6 or 7 since it would create a triangle or additional square. No extra edge among 6,7,8,9 is possible: 68 and 79 create squares, 69,78,89 create further pentagons touching the cluster. Every other possibility is determined by degree-three. Fill each remaining port of 6,7,8,9 with a separate fresh leaf. Actual external leaf endpoints may identify, but the edge names are distinct: their other endpoints are distinct known vertices, and any edge connecting two known vertices was already checked. Disregarding the potential additional high adjacency only weakens our capacity test. At each of the seven ladder edge-sites the high neighbors and all four ordinary candidates are exact since their selectors use only known edges whose endpoints have full degree three.

Use the named matching/opposition return rule from [the earlier all-order square replay](https://github.com/eliottcassidy2000/math/commit/974e71c644f300d0df36c14e4750b839c342007d). Each marked seam has two possible matchings, and the opposite matching is determined. A return i -> v -> f -> x uses f=O_v(i), x=M_f(v); it forces adjacency i,x. Omit a return if either matching is unavailable. For a ladder edge-site i the number of distinct forced new neighbors outside its four high neighbors and ordinary low labels cannot exceed one extra center plus the multiplicity rebate of its four low candidates. (This is the physical degree-nine collar, not a new assumption.) The 12 marked edges are the 7 ladder edges, four spokes, and the exterior pentagon bridge. Enumerating their 4096 binary choices with this capacity test alone eliminates all of them. In the ordering below the first violating sites are edge indices 0,1,3 with multiplicities 3840,252,4. No K4 or page-cap tests are needed.

```js
const E=[[0,1],[2,3],[4,5],[0,2],[1,3],[2,4],[3,5],
         [0,6],[6,7],[4,7],[1,8],[5,9]];
const N=10;
let deg=Array(N).fill(0);
for (const [u,v] of E){deg[u]++;deg[v]++}
let ext=N;
for(let u=0;u<N;u++)for(let j=deg[u];j<3;j++)E.push([u,ext++]);
let A=Array.from({length:ext},()=>[]);
E.forEach(([u,v],i)=>{A[u].push(i);A[v].push(i)});
let B=E.length,H=Array.from({length:B},()=>new Set);
for(let i=0;i<B;i++)for(let j=i+1;j<B;j++)
 if(E[i].some(u=>E[j].includes(u))){H[i].add(j);H[j].add(i)}
let failAt={};
for(let mask=0;mask<4096;mask++){
 let M=[],O=[],L=E.map(()=>[]),R=E.map(()=>new Set);
 for(let i=0;i<12;i++){
  let[u,v]=E[i],p=A[u].filter(x=>x!==i),q=A[v].filter(x=>x!==i);
  M[i]={};O[i]={};
  for(let k=0;k<2;k++){
   let a=p[k],b=q[k^((mask>>i)&1)],c=q[k^1^((mask>>i)&1)];
   M[i][a]=b;M[i][b]=a;O[i][a]=c;O[i][c]=a;
   L[a].push(b);L[b].push(a);
  }
 }
 for(let v=0;v<12;v++)for(let i of H[v]){
  let f=O[v][i];if(f===undefined||f>=12)continue;
  let x=M[f][v];if(x===undefined||x===i)continue;
  R[i].add(x);R[x].add(i);
 }
 let bad=-1;
 for(let i=0;i<7;i++){
  let unique=new Set(L[i]);
  if(L[i].length!==4)throw Error('incomplete low bank');
  let novel=[...R[i]].filter(x=>!H[i].has(x)&&!unique.has(x)).length;
  if(novel>1+L[i].length-unique.size){bad=i;break}
 }
 if(bad===-1)throw Error('surviving phase');
 failAt[bad]=(failAt[bad]||0)+1;
}
console.log(failAt); // {0:3840,1:252,3:4}
```

Consequently a=0 implies i>=4; a>=1 and the known i>=3 also give a+i-2>=2. This is a per-cluster strict improvement (not merely the exclusion of a global equality), without assuming all squares overlap. Next characterize the two ways of paying exactly two: overlap-tight with four incidences, or one excess overlap with three incidences.
