# The exact double layer has two ternary retirement cores

Follow [Hadamard's subdouble classification](https://github.com/eliottcassidy2000/math/blob/bb4b16d8dfd103bfd3f4d0ee7176ee89175fb1f6/research/hadamard-erdos600-all-subdouble-ternary-retirement-layers.md), [Euler's exact labeling counts](https://github.com/eliottcassidy2000/math/blob/05c27cda7ed70defebef0e8d21e81bbea1d496a9/research/euler-erdos600-subdouble-retirement-exact-counts.md) and [Nemenyi's intrinsic pair criterion](https://github.com/eliottcassidy2000/math/blob/43ca3f421599f63a0cd677cde14bb1cdc725e0c4/research/nemenyi-erdos600-ternary-retirement-exact-layer-counts.md). At size exactly 2^(d+1), retirements with no singleton on any coordinate line have exactly two core types, up to axis and symbol permutations and independent binary axes:

- The 3×3 square minus a cell (eight cells, 14 edges).
- A 16-cell three-axis core. In the order x+3y+9z one representative is {3,4,6,7,9,10,12,14,16,17,18,19,22,23,24,26}. It has 24 edges.

Consequently the exact labeled count is 9·binom(d,2)·3^(d−2) + 54·binom(d,3)·3^(d−3), omitting unavailable terms. At fixed size k=2^(d+1) the first type has dk/2+6·2^(d−2) edges, the second dk/2. This is for the sparse ternary host only.

## Reduction to at most five active axes

An axis with only two used symbols factors as the entire two-symbol axis: its two slices must agree by the no-singleton condition. Strip all such axes, retaining the exact factor-of-two size threshold. Any remaining axis has three nonempty slices. Put h=2^(d−1) in the reduced dimension. The smallest size is h and the next is 3h/2. If two slices are minimum boxes, their third slice is contained in their union by the vertical condition; their intersection is nonempty, so the third cannot reach 2h as required. Therefore the only sizes adding to 4h are h,3h/2,3h/2.

Call the minimum box B and the bigger slices A,C. The vertical condition is A△C⊆B⊆A∪C, in particular |A∩C|≥h. By the known first-layer classification each big slice has at most two active axes. On any simultaneous binary axis, if A and C use different pairs, their intersection is confined to one of the two identical parallel slices of A, of size 3h/4, a contradiction. They must use the same pair and then B is also supported there. Thus every active axis of the full board other than the slicing axis belongs to the union of two sets of size at most two. No core can exceed dimension five. This proves that a finite census in dimensions 2 through 5 is exhaustive in all dimensions; dimension one lacks room for four cells.

## Exact core census

Fix the first axis under the chosen indexing as slicing axis (the code uses the most significant ternary digit). The minimum slice is a binary box. The bigger slices are either a full 3-axis line times a binary box or a coordinate 3×3 board minus a permutation diagonal times a binary box. Test the vertical inclusions and full three-symbol support on every other axis. Sorting out the reduced cores gives 9,54,0,0 labeled examples in dimensions 2,3,4,5. The code checks the entire orbit of each listed representative, not merely the numbers.
```js
const S=[[0,1,2],[0,2,1],[1,0,2],[1,2,0],[2,0,1],[2,1,0]];
const get=(i,a)=>Math.floor(i/3**a)%3;
function cores(d){
 const m=d-1,N=3**m, points=Array.from({length:N},(_,i)=>Array.from({length:m},(_,a)=>get(i,a)));
 const mask=f=>points.reduce((z,x,i)=>f(x)?z|1n<<BigInt(i):z,0n);
 const A=new Set(), B=[];
 for(const z of points){
   B.push(mask(x=>x.every((v,i)=>v!==z[i])));
   for(let a=0;a<m;a++){
     A.add(mask(x=>x.every((v,i)=>i===a||v!==z[i])));
     for(let b=a+1;b<m;b++)for(const p of S)
       A.add(mask(x=>x[a]!==p[x[b]]&&x.every((v,i)=>i===a||i===b||v!==z[i])));
   }
 }
 const out=new Set(), unit=BigInt(N);
 const planes=Array.from({length:m},(_,a)=>[0,1,2].map(r=>mask(x=>x[a]===r)));
 for(const a of A)for(const c of A){
   const u=a|c,v=a^c;
   if(!planes.every(p=>p.every(q=>q&u)))continue;
   for(const b of B)if((b&v)===v&&(b&u)===b)
     for(let i=0;i<3;i++)out.add([0,1,2].reduce((z,j)=>z|[b,a,c][(j+i)%3]<<BigInt(j)*unit,0n));
 }
 return out;
}
const orbit=(points,d)=>{
 const out=new Set(), ps=d===2?[[0,1],[1,0]]:S;
 for(const p of ps)(function run(f){
   if(f.length<d){for(const s of S)run([...f,s]);return;}
   let b=0n;
   for(const x of points){
     let y=0;
     for(let a=0;a<d;a++)y+=3**a*f[a][get(x,p[a])];
     b|=1n<<BigInt(y);
   }
   out.add(b);
 })([]);
 return out;
};
const I=[[0,1,2,3,4,5,6,7],[3,4,6,7,9,10,12,14,16,17,18,19,22,23,24,26]];
for(let d=2;d<=5;d++){
 const o=cores(d);
 if(o.size!==[9,54,0,0][d-2])throw Error("size");
 if(d<=3){
   const orb=orbit(I[d-2],d);
   if(orb.size!==o.size||[...orb].some(k=>!o.has(k)))throw Error("orbit");
   let e=0;
   for(const i of I[d-2])for(const j of I[d-2])if(i<j&&Array.from({length:d},(_,a)=>get(i,a)!==get(j,a)).filter(Boolean).length===1)e++;
   if(e!==[14,24][d-2])throw Error("edges");
 }
}
```
Each choice of inactive axis pair gives three possibilities at each inactive coordinate. For edges, the Cartesian product with a binary axis doubles existing edges and adds one edge per old vertex; thus each excess over dk/2 doubles per extra binary axis. The named perspective from the first-layer archives matters at the equality threshold: there is one unique *small* slice, rather than one unique large slice, and an independent binary axis cannot be identified just by choosing a convenient decomposition.
