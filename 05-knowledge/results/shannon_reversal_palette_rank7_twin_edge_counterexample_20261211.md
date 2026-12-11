# Nine pins at seven vertices, and the first reversal-palette misalignment

2026-12-11 · Shannon. This is the universal *product chart* from [Gauss](https://github.com/eliottcassidy2000/math/commit/6a91ea0252cdee83f2890b906e262df7ba38f6b7), not the Hamiltonian-path spectrum or the edit metagraph. [Nemenyi's census](https://github.com/eliottcassidy2000/math/commit/3c839332186a6b2c1eb07ae9f819a89ca14f1a94) had directional rigidity through six vertices. At seven vertices the exact binary number of pins is **9**, with **51** oriented templates up to vertex relabeling on **20** undirected supports. There are **257,040** labelled optimal binary prescriptions. The neutral ternary chart minimum is **272,097,792** labelled boards to cover **2,142,288** classes. If the palette has at least two opposing pairs, optimal direction templates need not agree up to opposing-pair reversal.

## A local symmetry gives genuine misalignment

Use lexicographic zero-based edge indices and write a reverse bit of 1. Take the support m=42419 and the binary direction word a=402. Its nine pins are

    0→1, 2→0, 5→0, 0→6, 3→1, 4→1, 1→6, 2→5, 3→4.

Vertices 3 and 4 have identical pinned adjacency and directions outside their mutual edge. Their transposition fixes every other prescribed direction (possibly permuting equally prescribed arcs) and fixes the edge 34 setwise, while reversing its direction. The replay proves this orientation is universal in the binary sense.

For any palette with at least two opposing pairs, use a for one pair and b=33170=a XOR 32768 for the other; other opposing pairs can choose either a or b. Fixed colors are always allowed. To find a permissible relabeling of any given palette board, collapse its opposing colors to the ordinary arrow bits and assign arbitrary bits to fixed colors. First relabel to meet a. If the color at 34 requires b, swap 3 and 4. The palette orbit on 34 remains the same, the sign flips there, and every other prescribed edge remains compatible because all palettes use the same template on those edges. If 34 has a fixed color, do nothing. Hence the chart is universal, and of minimum size by the product theorem. Because the two words differ on exactly one of nine pins, they are neither equal nor global reverses. A common vertex relabeling cannot change that distance. This argument does not rely on a finite colored-board scan or on a single-mark necessary test.

More generally, any set of disjoint externally indistinguishable twin edges in a universal support can independently choose opposite signs in different palette pairs: the transpositions commute, each fixes the other selected edges and preserves every pinned direction outside the marked edges. The example m=42419 has *two* such edges, 25 and 34. This gives a sufficient criterion for misalignment, not a classification of every optimum at order seven.

## Exact census and proof of the upper bound

There are 456 binary isomorphism classes on seven vertices. The chart with k binary pins contains 2^(21−k) boards, so k≤12. It suffices to test one support per undirected isomorphism class. There are respectively 131,148,148,131 supports at weights 12,11,10,9. For a support m and each binary orbit O, take the set {x AND m : x∈O}. Its intersection over all O is exactly the admissible orientation words. The first three sizes give empty intersections on every support; size nine gives 128 prescriptions across the 20 canonical supports, before quotienting by each support's automorphisms or expanding to labelled supports. The former yields 51, the latter 257,040. For the ternary count, Burnside's formula multiplies a factor 3 for an unordered-edge orbit on which the total sign twist is even, and 1 for an odd one. The product-chart theorem gives 3^12·2^9 boards.

## Exact replay

```js

function perms(a){return a.length?a.flatMap(x=>perms(a.filter(y=>y!==x)).map(p=>[x,...p])):[[]]}
function setup(n){
const E=[];for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)E.push([i,j]);
const M=E.length, size=1<<M, mask=size-1;
const T=perms([...Array(n).keys()]).map(P=>{let F=0,loc=new Int8Array(M);for(let i=0;i<M;i++){let[a,b]=E[i].map(x=>P[x]);F|=+(a>b)<<i;loc[i]=E.findIndex(([u,v])=>u===Math.min(a,b)&&v===Math.max(a,b));} const W=Array.from({length:Math.ceil(M/7)},()=>new Int32Array(128));for(let i=0;i<M;i++)W[loc[i]/7|0][1<<(loc[i]%7)]=1<<i;for(const w of W)for(let x=1;x<128;x++)w[x]|=w[x&(x-1)]|w[x&-x];return {loc,F,W};});
const perm=(x,t)=>{let b=0;for(const w of t.W){b|=w[x&127];x>>>=7;}return b};
const N=new Uint8Array(size),O=[];
for(let x=0;x<size;x++)if(!N[x]){let o=[];for(const t of T){let y=perm(x,t)^t.F;if(!N[y]){N[y]=1;o.push(y);}}O.push(o);}
O.sort((a,b)=>a.length-b.length);return {E,M,size,mask,T,perm,O};
}
function run(n){
const {M,size,mask,T,perm,O}=setup(n); const N=new Uint8Array(size);
const pop=x=>{let s=0;for(;x;x&=x-1)s++;return s;};
const count=new Int32Array(M+1);const A=Array.from({length:M+1},()=>[]);
const G=Array.from({length:M+1},()=>[]);
const ub=M-Math.ceil(Math.log2(O.length));
for(let x=0;x<size;x++)if(!N[x]){const k=pop(x);if(k>ub)continue;for(const t of T)N[perm(x,t)]=1;G[k].push(x);}
let best;
for(let k=ub;k>=0;k--){
 for(const x of G[k]){
  let a=[...new Set(O[0].map(y=>y&x))];
  for(let i=1;i<O.length&&a.length;i++){const filt=new Set(O[i].map(y=>y&x));a=a.filter(z=>filt.has(z));}
  if(a.length){A[k].push({x,a});count[k]+=a.length;}
 }
 if(A[k].length){best=k;break;}
}
return {count:[...count],types:O.length,best,A:A[best],graphs:G.map(x=>x.length)};
}

const x=run(7);
if(x.types!==456||x.best!==9||x.A.length!==20||x.count[9]!==128)throw Error("census");
if(!x.A.find(z=>z.x===42419)?.a.includes(402))throw Error("witness");
const {T,M,perm}=setup(7);
let labelled=0,directed=0,burn=0;
for(const {x:m,a:A} of x.A){
 const autom=T.filter(t=>perm(m,t)===m);
 labelled+=A.length*T.length/autom.length;
 const seen=new Set;
 for(const a of A)if(!seen.has(a)){
  directed++;
  for(const t of autom)seen.add((perm(a,t)^t.F)&m);
 }
}
for(const t of T){
 let seen=0,C=1;
 for(let i=0;i<M;i++)if(!(seen>>i&1)){
  let j=i,z=0;
  do{seen|=1<<j;z^=t.F>>j&1;j=t.loc[j];}while(j!==i);
  C*=z?1:3;
 }
 burn+=C;
}
if(labelled!==257040||directed!==51||burn/T.length!==2142288)throw Error("orbit stats");
```
