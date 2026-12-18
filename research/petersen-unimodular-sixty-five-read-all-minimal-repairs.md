# Sixty-five integer reads recover all sixty-five minimal Petersen repairs

Here we attach a weight to **every minimal planar deletion**, including the five exceptional triples, not just the sixty pairs. A drawing reads the sum of the weights of the minimal deletions it serves. The [nineteen-frame cover](https://github.com/eliottcassidy2000/math/blob/9069cc56e7127c755749a5dea6c95aec6c7fad17/research/cauchy-petersen-nineteen-frames-all-minimal-planar-repairs.md) answers which repairs can be served at least once. For reconstruction, the exact budget is **65 straight integral drawings, with exactly 26 having three crossings and the other 39 having two**. This is optimal both in total number and in number of drawings with at least three crossings. A single determinant-±1 bank suffices. Nothing here presumes that weights are positive.

## Four edge sums and an anchor

The no-mixing theorem in the nineteen-frame result says that a frame has nonzero support in at most one of the two sectors. In the exceptional sector, [the two-omitted-label construction](https://github.com/eliottcassidy2000/math/blob/5b5459f7b08fefbce87429c7276e5f8690ed03ea/research/petersen-common-integral-frames-for-omitted-label-triples.md) provides every two-triple sum with three crossings, and no frame can serve three triples. Pair sums alone generate the index-two even-sum lattice in five coordinates, not the full integer lattice. Indeed their coefficients sum to two, and the pair sums on a connected odd cycle with attached tree edges generate every vector of even total (alternatively, on K₅ take differences of rows sharing one label, then obtain twice a named unit vector).

The determinant witness below gives a new **three-crossing singleton**: it serves T₀ alone. Each of its three crossings hits a different edge in T₀; the three opposite edges do not constitute any exceptional triple. All six crossing edges are distinct, so no two-edge deletion hits all three. By the [three-center rational-distance density theorem](https://link.springer.com/article/10.1007/s10711-025-01019-0), each vertex of the cubic graph can be placed rationally at rational distances to its already placed neighbors, inside a sufficiently small prescribed open neighborhood. With an auxiliary center when needed, this preserves the determinant witness's strict signs and keeps the crossings distinct. One global scale makes all lengths and coordinates integer.

Use the singleton to read w₀ and four double frames to read w₀+w_i for i=1,2,3,4. The five-by-five block has determinant 1, and reconstruction just subtracts the anchor. This also gives the **sharp noise amplification 2** in the exceptional sector among five-read integral banks using exactly one singleton frame: the four pair rows must form a spanning tree (a component without the singleton would be invisible to its constant vector modulo 2); along a path, the inverse row has alternating entries of magnitude one on each edge and one on the anchor. The worst absolute row sum is therefore one plus the rooted tree's eccentricity, minimized by the star. With no singleton the integer-combination task is impossible, though rational recovery followed by a division by two is possible.

## Combined budget

Take the [39+21 unimodular pair-sector bank](https://github.com/eliottcassidy2000/math/blob/c282cc5f71b856b93de0986b0ee1c0c5d482fa67/research/petersen-unimodular-sixty-read-atlas-one-three-crossing-orbit.md) and adjoin these five triple-sector rows. The two sectors do not mix, so the resulting square matrix is unimodular. At least 65 total rows are needed for arbitrary input by dimension. The pair sector needs at least 21 rows beyond the mod-two rank 39 supplied by all two-crossing frames. Any frame serving a genuine triple has at least three crossings, since choosing one edge from each of at most two crossings would give a legal planar pair or singleton. The no-mixing theorem therefore requires another five expensive reads for the five-dimensional triple sector, giving the independent lower bound 26. The construction attains it.

## Exact singleton replay

```js
const E=[[0,1],[5,7],[0,5],[1,2],[6,8],[1,6],[2,3],[7,9],[2,7],[3,4],[8,5],[3,8],[4,0],[9,6],[4,9]], L=["0,2","1,3","2,4","0,3","1,4","3,4","0,4","0,1","1,2","2,3"], P=[[0,22],[25,156],[19,32],[105,14],[76,-35],[24,101],[80,43],[43,77],[97,50],[33,33]];
const expected=[[2,3],[5,10],[6,14]];
const check=(w,E)=>{
const key=(i,j)=>i<j?`${i},${j}`:`${j},${i}`, cross=(u,v)=>u[0]*v[1]-u[1]*v[0],sub=(u,v)=>u.map((x,i)=>x-v[i]);
return w.map(({p,T})=>{const D=(a,b,c)=>cross(sub(p[b],p[a]),sub(p[c],p[a]));for(let i=0;i<10;i++)for(let j=i+1;j<10;j++)for(let k=j+1;k<10;k++)if(!D(i,j,k))throw Error("collinear");let hits=[],X=[];
for(let i=0;i<15;i++)for(let j=i+1;j<15;j++){const [a,b]=E[i],[c,d]=E[j];if(D(a,b,c)*D(a,b,d)<0&&D(c,d,a)*D(c,d,b)<0){hits.push(key(i,j));const u=sub(p[b],p[a]),v=sub(p[d],p[c]);const q=cross(u,v),n=cross(sub(p[c],p[a]),v);X.push([p[a][0]*q+u[0]*n,p[a][1]*q+u[1]*n,q]);}}
if(String(hits.sort())!==String(T.map(e=>key(...e)).sort()))throw Error("wrong crossing");
for(let i=0;i<X.length;i++)for(let j=0;j<i;j++)if(X[i].slice(0,2).every((z,k)=>z*X[j][2]===X[j][k]*X[i][2]))throw Error("triple concurrency");
return hits;});
};
check([{p:P,T:expected}],E);
const T=Array.from({length:5},(_,i)=>E.flatMap(([u,v],j)=>!L[u].split(",").includes(String(i))&&!L[v].split(",").includes(String(i))?[j]:[]));
const hit=t=>expected.every(c=>c.some(e=>t.includes(e)));
if(String(T.map(hit))!=="true,false,false,false,false"||new Set(expected.flat()).size!==6)throw Error("singleton");
console.log({crossings:expected,serves:T.map(hit)});
```

This is exact reconstruction of drawing readouts, not a new representation bound for Pollock.
