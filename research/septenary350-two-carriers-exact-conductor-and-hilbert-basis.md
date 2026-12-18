# Both 350-row carriers have conductor 23 and the same 21 primitive banks

Start with the [two small cofinite Fano carriers](https://github.com/eliottcassidy2000/math/blob/e9ceec3e76455d11c23a6b42d7cacaf08b1277a6/research/septenary39-target-specific-cofinite-carriers-350.md). Under the order-21 Singer normalizer, both have **exactly the same** positive scale semigroup
```
<7,13,16,24,25>.
```
The first positive scale is **7**, the last missing scale is **22**, and every scale from **23 onward** works. The smallest positive witnesses at scales 7 and 13 actually use just 228 and 273 named permutations respectively (with repetitions); their union with the remaining generator supports fills the carrier. This is not the unrestricted scale-three construction, which uses a different carrier.

## Three coordinates make the two carriers identical

On each carrier restrict to its 26 order-21 orbits and row-reduce the 1,225 exact cell equations. Both systems have rank 23. At scale d, write the last three free orbit coefficients as h−y, 2y, c, in lexicographic orbit order. The two systems have the same multiset of the 23 pivot expressions: their marked orbit weights differ by a permutation of those expressions, not by forgetting a positivity check. For example, the four expressions with denominator eight involving c are
```
(3d−17h−4y+c)/8, (−5d+31h+12y+c)/8,
(−5d+43h+c)/8, (3d−5h+c)/8.
```
The pivot that reads h−y plus half the second free orbit forces that free coefficient to be even. The full set of integrality tests reduces to h≡y mod 2 and c≡5d−43h mod 8. Requiring nonnegative free and pivot weights then gives just
```
0 ≤ y ≤ h,       6h+y ≤ d ≤ 7h+y,
max(0,17h+4y−3d,5d−31h−12y) ≤ c ≤ min(8h+y−d,d−4h−3y).
```
These formulas are equivalent to all 26 nonnegative-integer tests. In particular the 5-primary issue in finding a signed lift on the full support does not produce a further congruence on these three coordinates.

## Exact scale set and primitive banks

At each d, enumerate h up to floor(d/6), y in its parity class, and c in the single specified residue class. The minima by residue modulo 7 are [0,29,16,24,25,26,13]; scale seven is itself feasible. Subtracting copies of seven reduces every admissible scale to one of those minima, and all shifts of each minimum by seven work. This proves the conductor and scale generators.

Keeping the three coordinates instead of just their scale gives **21 indecomposable banks**, in the common coordinate system (d,h,y,c):
```
[[7,1,1,0],[13,2,0,3],[16,2,2,2],[21,3,1,0],[24,4,0,4],[25,4,0,1],[30,4,2,2],[32,5,1,9],[36,6,0,2],[36,6,0,10],[40,5,5,1],[48,8,0,0],[48,8,0,16],[52,7,3,7],[54,7,5,1],[62,10,0,0],[64,8,8,0],[68,9,5,1],[78,10,8,0],[92,12,8,0],[106,14,8,0]]
```
For completeness, intersect the homogeneous inequalities with d=1. This is a compact three-dimensional polytope; its vertices are obtained by intersecting triples of walls. The nine primitive lattice rays of the original cone are
```
[[48,8,0,0],[62,10,0,0],[48,8,0,16],[13,2,0,3],[7,1,1,0],[64,8,8,0],[16,2,2,2],[106,14,8,0],[52,7,3,7]]
```
Any cone point is a nonnegative combination of at most four rays. The sum of the four largest ray scales is 284. For a point of scale ≥284 some ray has coefficient at least one and can be subtracted, leaving a nonzero lattice point in the cone. Hence it suffices to test scales below 284. There are 49,443 positive points there. Scanning in increasing scale, a point is decomposable exactly when subtracting an already found indecomposable yields another cone-lattice point; a lower-scale summand can always be decomposed until an indecomposable is reached. Primitive scale 106 is not needed to generate the scale semigroup, yet its named ray is indecomposable.

The two carriers also share the exact counting function: it is an Ehrhart quasipolynomial in d of degree three. The least common multiple of primitive ray scales gives period **dividing 28,706,496** (not a minimal period claim). The leading coefficient is **2944525/107477121024**: triangulate the d=1 cross-section with the following tetrahedra, using zero-based indices into the ray list above and normalizing the rays by their first coordinate:
```
[[0,5,4,6],[0,8,7,5],[0,8,5,6],[0,3,1,7],[0,3,7,8],[0,6,2,3],[0,6,3,8],[0,4,2,6]]
```
The resulting Euclidean volume in (h,y,c) is divided by 16, the index of the affine lattice specified by the parity and the mod-eight condition. The triangulation fans from vertex 0 over all boundary facets not containing it. The leading term is independent of d because the affine congruences are compatible and have index 16 for every d.

The [392-row cone computation](https://github.com/eliottcassidy2000/math/blob/bf6ab36376b8a6b6a50f7f0a89ea3bbb3b732693/research/septenary392-normalizer-hilbert-basis-27.md) motivates retaining decompositions of banks rather than just decompositions of scales; the [one-law rounding comparison](https://github.com/eliottcassidy2000/math/blob/7b20a6d7aca3df5f7306cbfeeafc0c8420cfb0ad/research/dyadic-rounding-sharp-run-cap-robin-bound.md) motivates testing a claim after explicitly retaining the boundary terms; and the [near-capacity guard witness](https://github.com/eliottcassidy2000/math/blob/8a5014cf29a58fe758923ffaa06010b5b5430fdb/research/gilbreath-hub-near-capacity-physical-word-gluing.md) distinguishes a common physical word from equality of scalar counts. Here the two 350-row carriers are identified by an actual permutation of their reduced coefficient expressions.

## Strictly positive occupation of all 350 named rows

Requiring every orbit weight to be *strictly* positive changes the first scale from seven to **20**, and the conductor from 23 to **43**. The strictly positive scale minima modulo seven are **[49,36,37,45,32,33,20]**. The six minimal strictly positive banks, under addition of any nonnegative bank, are
```
[[20,3,1,3],[32,5,1,1],[37,5,3,2],[59,8,4,7],[61,8,6,1],[75,10,6,1]]
```
Strict positivity here is exactly membership in the relative interior of the cone: each of the 26 coordinates is nonnegative everywhere and is positive on the original seed, so none defines an identically zero functional. In the four-coordinate description the cone has full dimension, and requiring every displayed wall inequality to be strict is equivalent to interior membership (including nonzero redundant inequalities). For completeness, for any point of scale **greater** than 284 a combination of four rays has one coefficient strictly greater than one. Subtracting that ray leaves the same positive ray support, so the point stays in the relative interior; equivalently any functional positive before subtraction remains positive, since all terms are nonnegative and no positive coefficient goes to zero. At scales through 284 check 40,190 strict lattice points; it suffices to test subtraction of any of the 21 nonnegative primitive banks. A strict remainder stays strict after adding any nonnegative bank, so testing primitive subtractions loses nothing. For the scale minima, adding any scale-seven bank to an interior bank keeps it interior.

## Exact replay

Use the setup through `cols` from the [normalizer multiset theorem](https://github.com/eliottcassidy2000/math/blob/5a24d6c29418f50290fbbcd25c100048c235313e/research/septenary39-singer-normalizer-all-scales-from-three.md), before `function no`. Append:
```js

const list=["2143576","1235476","1254637","1543276","1237654","1257634","1256437","1367452"];
const gcd=(x,y)=>y?gcd(y,x%y):x<0n?-x:x;
const q=(a,b=1n)=>{if(!b)throw Error("zero");if(!a)return [0n,1n];const g=gcd(a,b)*(b<0n?-1n:1n);return [a/g,b/g];};
const sub=(a,b)=>q(a[0]*b[1]-b[0]*a[1],a[1]*b[1]),mulq=(a,b)=>q(a[0]*b[0],a[1]*b[1]),div=(a,b)=>q(a[0]*b[1],a[1]*b[0]);
function prep(L){
 const chosen=new Set(L.flatMap(k=>orbit(k).map(x=>ix.get(x.join()))));
 const idx0=cols.filter(([i,C])=>chosen.has(i)),C=Array.from({length:1225},()=>Array(idx0.length+1).fill(0));
 for(let j=0;j<C.length;j++)C[j][idx0.length]=desired[j];
 for(const [[i,V],n] of idx0.map((x,i)=>[x,i]))for(const [j,w] of V)C[j][n]=w;
 const M=[...new Map(C.map(x=>[x.join(),x])).values()].map(a=>a.map(x=>q(BigInt(x))));
 let st=0;const piv=[];
 for(let j=0;j<idx0.length;j++){
  const i=M.findIndex((r,i)=>i>=st&&r[j][0]);if(i<0)continue;[M[i],M[st]]=[M[st],M[i]];
  const f=M[st][j];M[st]=M[st].map(a=>div(a,f));
  for(let k=0;k<M.length;k++)if(k!==st&&M[k][j][0]){const w=M[k][j];M[k]=M[k].map((x,c)=>sub(x,mulq(w,M[st][c])));}
  piv.push(j);st++;
 }
 const free=Array.from({length:idx0.length},(_,i)=>i).filter(i=>!piv.includes(i));
 return {N:chosen.size,v:idx0.map(([i])=>perms[i].join("")),sz:idx0.map(([i])=>O.get(i).length),piv,free,k:M.slice(0,st).map(r=>[r.at(-1),...free.map(j=>q(-r[j][0],r[j][1]))].map(x=>x.map(String)))};
}
const result=[prep([...list,"1347562"]),prep([...list,"1347256"])];
if(result.some(t=>t.N!==350||t.v.length!==26||t.piv.length!==23||t.free.join()!=="23,24,25")||
 JSON.stringify(result[0].k.toSorted())!==JSON.stringify(result[1].k.toSorted()))throw Error("carrier comparison");
console.log(result);


function model(d){
 const C=[];for(let h=0;6*h<=d;h++)for(let y=h%2;y<=h;y+=2){
   if(6*h+y>d||7*h+y<d)continue;
   const lo=Math.max(0,17*h+4*y-3*d,5*d-31*h-12*y),hi=Math.min(8*h+y-d,d-4*h-3*y);
   const c=lo+((5*d-43*h-lo)%8+8)%8;
   if(c<=hi)C.push([h,y,c,1+Math.floor((hi-c)/8)]);
 }
 return C;
}
const gc=(a,b)=>b?gc(b,a%b):Math.abs(a);
const F=[[0,1,0,0],[0,0,1,0],[0,1,-1,0],[0,0,0,1],[1,-6,-1,0],[-1,7,1,0],[3,-17,-4,1],[-5,31,12,1],[-1,8,1,-1],[1,-4,-3,-1]];
const det=A=>A.length===1?A[0][0]:A[0].reduce((s,x,i)=>s+(i%2?-1:1)*x*det(A.slice(1).map(r=>r.filter((_,j)=>j!==i))),0);
const rays=new Map;
for(let i=0;i<F.length;i++)for(let j=i+1;j<F.length;j++)for(let k=j+1;k<F.length;k++){
 let A=Array.from({length:4},(_,t)=>(t%2?-1:1)*det([F[i],F[j],F[k]].map(row=>row.filter((_,l)=>l!==t))));
 if(!A[0])continue;if(A[0]<0)A=A.map(x=>-x);
 if(F.some(row=>row.reduce((s,x,l)=>s+x*A[l],0)<0))continue;
 const g=A.reduce(gc,0);A=A.map(x=>x/g);
 let m=1;while(m*(A[1]-A[2])%2||m*(A[3]-5*A[0]+43*A[1])%8)m++;
 A=A.map(x=>x*m);rays.set(A.join(),A);
}
const B=[...rays.values()],N=B.map(x=>x[0]).sort((a,b)=>b-a).slice(0,4).reduce((s,x)=>s+x,0);
const good=(d,h,y,c)=>(h-y)%2===0&&(c-5*d+43*h)%8===0&&F.every(r=>r[0]*d+r[1]*h+r[2]*y+r[3]*c>=0);
const ind=[];let points=0;
for(let d=1;d<N;d++)for(const [h,y,c,m] of model(d))for(let j=0;j<m;j++){
 const w=c+8*j;points++;
 if(!ind.some(([e,a,b,z])=>good(d-e,h-a,y-b,w-z)))ind.push([d,h,y,w]);
}
const ap=Array.from({length:7},(_,r)=>{for(let d=r;d<=N;d+=7)if(model(d).length)return d;});
if(JSON.stringify(ap)!=="[0,29,16,24,25,26,13]"||points!==49443||N!==284||JSON.stringify(ind)!=="[[7,1,1,0],[13,2,0,3],[16,2,2,2],[21,3,1,0],[24,4,0,4],[25,4,0,1],[30,4,2,2],[32,5,1,9],[36,6,0,2],[36,6,0,10],[40,5,5,1],[48,8,0,0],[48,8,0,16],[52,7,3,7],[54,7,5,1],[62,10,0,0],[64,8,8,0],[68,9,5,1],[78,10,8,0],[92,12,8,0],[106,14,8,0]]")throw Error("census");
console.log({rays:B,cutoff:N,points,hilbert:ind,apery7:ap});


const strict=(d,h,y,c)=>(h-y)%2===0&&(c-5*d+43*h)%8===0&&F.every(r=>r[0]*d+r[1]*h+r[2]*y+r[3]*c>0);
const I=[],minStrict=Array(7).fill(-1);let interiorPoints=0;
for(let d=1;d<=N;d++)for(const [h,y,c,m] of model(d))for(let j=0;j<m;j++){
 const w=c+8*j;if(!strict(d,h,y,w))continue;interiorPoints++;
 if(minStrict[d%7]<0)minStrict[d%7]=d;
 if(!ind.some(([u,a,b,v])=>strict(d-u,h-a,y-b,w-v)))I.push([d,h,y,w]);
}
if(interiorPoints!==40190||JSON.stringify(minStrict)!=="[49,36,37,45,32,33,20]"||JSON.stringify(I)!=="[[20,3,1,3],[32,5,1,1],[37,5,3,2],[59,8,4,7],[61,8,6,1],[75,10,6,1]]")throw Error("interior census");
```
