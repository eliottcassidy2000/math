# The literal Singer octad has an A7 × S3 carrier stabilizer

[Euler's folded octad](https://github.com/eliottcassidy2000/math/commit/69b8084c7e3c0cdaa8c0c7a958b7c19bdfab9b21) records rank eight on duads and rank four on tetrads. Those ranks alone allow all eight-label permutations. The physical eight-dimensional carrier has a stricter geometry: **exactly the even label permutations lift, once an affine translation of bivectors is allowed**. With zero kept fixed, its linear chart-word stabilizer is A7 × S3, order 15,120. Fixing the original physical mark leaves 336 elements. In particular the known fourteen-chart flag cannot be converted to the standard flag by a carrier symmetry of the old bank.

## A 4-by-2 tensor chart

Use the literal [Shannon orbit](https://github.com/eliottcassidy2000/math/commit/3ce49528f4f65d60768fd43bdfe934c232c4b0f8) in its displayed order, with coordinates encoded by eight-bit masks. Change to this basis:

    (u1,u2,u3,u4,v1,v2,v3,v4) = (1,2,4,64,24,48,56,128).

The carrier is W⊗H with W=F₂^4, H=F₂²: u_i=w_i⊗h1 and v_i=w_i⊗h2. In this basis every old bivector is represented by the block matrix [[0,A],[A,0]], where A is alternating 4-by-4. With lexicographic pair coordinates in A, the eight words have masks

    0, 23, 57, 54, 37, 12, 26, 43.

They span the six-dimensional alternating space; the basis change is checked directly below. For each rank-two A with column-space L, its old bivector has support L⊗H. All 35 two-planes L in W occur. Their nonzero points fall into precisely 15 classes of three (the nonzero points of each w⊗H for w≠0) and 35 classes of six (those tensors of rank two with the same two-dimensional W-support) by incidence with these tetrad supports. Equivalently the intersections of distinct tetrad supports, when nonzero, are exactly the 15 spaces w⊗H.

Every carrier linear transformation preserving the six-dimensional span must preserve these 15 two-spaces. Choose images of the four independent spaces w_i⊗H. Their W-labels form a basis, because the eight-dimensional sum remains direct. On each of the two-spaces the action is an invertible two-by-two map H_i. The image of (w_i+w_j)⊗H is again one of the 15 two-spaces; relative to the two image W-basis vectors this requires H_i h=H_j h for every h. All H_i are therefore the same. Conversely every tensor action A_0⊗H_0 with A_0∈GL₄(2), H_0∈GL₂(2), preserves the chart: in the block form the second factor acts on the fixed alternating pair tensor, invariant since its determinant is one. Thus the whole carrier normalizer of the six-space is exactly GL₄(2)×GL₂(2); the second factor acts trivially on it.

## Which chart permutations lift

On the six-space the first factor acts as the exterior square of GL₄(2), faithfully (fixing all decomposable bivectors fixes all two-planes and hence each W-line). At the folded-octad level the 28 rank-eight elements have a graph relation: two distinct ones have rank-eight sum precisely when their duads intersect. This is the line graph of K₈. Its maximal cliques of size seven are exactly the stars; they recover all eight labels, so its automorphism group is S₈. Conversely every label permutation acts linearly on folded even masks and preserves the ranks. This is the concrete duad version of the [Klein-quadric correspondence](https://webspace.maths.qmul.ac.uk/p.j.cameron/pps/pps8.pdf#page=5).

Now |GL₄(2)|=20,160, half of |S₈|, so its faithful image is the unique index-two subgroup A₈. Under a permutation σ the carrier sends old b_i=b_i+b_0 to b_(σ(i))+b_(σ(0)); adding b_(σ(0)) then realizes the actual affine permutation. Thus the group of transforms of the form b↦(∧²P)b+t preserving this octad is A₈×S₃. No odd permutation lifts in this interface. With t=0 we must fix label 0, giving A₇×S₃. On actual marked Gaussian words (1+m)Exp(b), a *linear* carrier symmetry of the unshifted bank must also fix m=1; the exact census is 336. This is a symmetry of chart words, not necessarily of a chosen column factorization of each word.

## The known 14-chart flag is not the standard flag

For a prefix subspace report how many of its nonzero vectors lie in each of the three four-spaces W⊗h, h≠0. These triples are preserved up to a common permutation. The [fourteen-chart witness](https://github.com/eliottcassidy2000/math/commit/a5cee609bb9e47520a8bf92eafcfa8d3e2a5bb54) has triples (3,0,0), (3,3,0), (7,7,3) in dimensions 2,4,6. The standard flag has (3,0,0), (7,1,1), (7,7,7). Already dimension four differs even under the larger normalizer of the six-space. The full orbit of the known flag under the unshifted octad stabilizer has size 7,560; no member is the standard flag. Neither this result nor the orbit count rules out a *different* fourteen-chart standard extension or a thirteen-chart extension on another flag.

The [old octahedral symmetry session](https://github.com/eliottcassidy2000/math/commit/84a158352c2cc537e42afbdb45160607e436cad2) used lines as the carriers of intersections rather than just recording the sizes of orbits. The transfer here is literal: intersections of rank-four supports expose a hidden 4-by-2 tensor geometry, and forgetting that geometry promotes even octad relabelings to all relabelings. This is a finite carrier and a chart analogy, not an absolute shtuka.

## Exact replay

The basis is recovered from the incidence classes and then verified by the alternating cross-block identity, independent of any guess at the stabilizer. The group/flag enumeration checks all 20,160 invertible four-dimensional changes; the proof above shows that nothing outside the tensor group is missed.

```js
const B=[0,34632516,1233944,8548444,33686360,9488192,41989916,43164676],E=[];
for(let i=0;i<8;i++)for(let j=i+1;j<8;j++)E.push([i,j]);
const pop=x=>{let n=0;for(;x;x&=x-1)n++;return n};
function rows(b){const A=new Uint8Array(8);for(let i=0;i<28;i++)if(b>>i&1){const [x,y]=E[i];A[x]^=1<<y;A[y]^=1<<x}return A}
function sub(V){let X=new Set([0]);for(const v of V)if(!X.has(v))for(const x of [...X])X.add(x^v);return X}
const tetrads=Array.from({length:128},(_,i)=>i).filter(x=>pop(x)===4);
const sp=tetrads.map(x=>sub(rows(B.reduce((a,b,i)=>a^(x>>i&1?b:0),0))));
const sig=Array.from({length:256},(_,v)=>sp.reduce((s,T,i)=>s|(T.has(v)?1n<<BigInt(i):0n),0n));
const bins=new Map();
for(let v=1;v<256;v++){const s=sig[v];if(!bins.has(s))bins.set(s,[]);bins.get(s).push(v)}
const hist={};for(const l of bins.values())hist[l.length]=(hist[l.length]||0)+1;
const ones=[...bins.values()].filter(x=>x.length===1).flat();

const L=[...bins.values()].filter(x=>x.length===3).sort((a,b)=>a[0]-b[0]),last=[];
for(const l of L)if(sub(last.flat()).has(l[0])===false){last.push(l);if(last.length===4)break}
const low=new Set(L.flat());
const [u,v]=last[0],U=last.map((l,i)=>i?l.find(x=>low.has(u^x)):u),V=last.map((l,i)=>i?l.find(x=>low.has(v^x)):v);
const coord=(forwards)=>{const inv=[];for(let x=0;x<256;x++)inv[forwards.reduce((a,b,i)=>a^(x>>i&1?b:0),0)]=x;return inv};
const f=U.concat(V),ci=coord(f);
function wedge2(v,w){let x=0;for(let j=0;j<28;j++){let [a,b]=E[j];if((((v>>a)&(w>>b))^((v>>b)&(w>>a)))&1)x^=1<<j}return x}
function act(b,P){return E.reduce((s,[i,j],k)=>s^(b>>k&1?wedge2(P[i],P[j]):0),0)}
const bars=B.map(b=>act(b,Array.from({length:8},(_,i)=>ci[1<<i])));

const invCi=Array.from({length:8},(_,i)=>ci[1<<i]);
const P4=Array.from({length:4},(_,i)=>Array.from({length:3-i},(_,j)=>[i,i+j+1])).flat();
function flat(z){let b=0;P4.forEach(([i,j],k)=>{const nm=E.findIndex(([u,v])=>u===i&&v===4+j);if(z>>nm&1)b|=1<<k});return b;}
const points=bars.map(flat),small=new Set(points),groups=[];
function w4(x,y){let out=0;P4.forEach(([i,j],k)=>{if((((x>>i)&(y>>j))^((x>>j)&(y>>i)))&1)out|=1<<k});return out}
function apply(L,x){return L.reduce((s,w,i)=>s^(x>>i&1?w:0),0)}
const ext4=(L,b)=>P4.reduce((s,[i,j],k)=>s^(b>>k&1?w4(L[i],L[j]):0),0);
const target=[1,2,4,8,16,32],source=[1,6,32,128,8,64];
const std=[2,4,6].map(n=>sub(target.slice(0,n)));
const orbitSizes=new Set(),orbitStd=new Set();let hit=null,markCount=0,all=0;
function tensor(A,h,j,x){
 const i=apply(A,x&15),k=apply(A,x>>4);
 return apply(f, ((h&1?i:0)^(j&1?k:0))|(((h&2?i:0)^(j&2?k:0))<<4));
}
for(let a=1;a<16;a++)for(let b=1;b<16;b++)for(let c=1;c<16;c++)for(let d=1;d<16;d++){
 const A=[a,b,c,d];if(sub(A).size!==16)continue;
 const pp=points.map(q=>ext4(A,q));if(!pp.every(q=>small.has(q)))continue;
 groups.push(A);
 for(let h=1;h<=3;h++)for(let j=1;j<=3;j++)if(h!==j){
  const P=invCi.map(x=>tensor(A,h,j,x));all++;
  if(P[0]===1)markCount++;
  const sb=source.map(x=>apply(P,x)),tw=[2,4,6].map(n=>sub(sb.slice(0,n)));
  const a=tw.map(s=>[...s].sort((x,y)=>x-y).join()).join("|");orbitSizes.add(a);
  if(tw.every((S,i)=>[...S].every(x=>std[i].has(x))))hit={A,h,j,P,sb};
 }
}

for(const b of bars){
 const M=rows(b);
 for(let i=0;i<4;i++)for(let j=0;j<4;j++){
  if((M[i]>>j&1)||(M[i+4]>>(j+4)&1))throw Error("nonzero same block");
  if((M[i]>>(j+4)&1)!==(M[j]>>(i+4)&1)||(i===j&&(M[i]>>(j+4)&1)))throw Error("nonalternating cross block");
 }
}
if(sub(points).size!==64)throw Error("wrong difference-space dimension");
function fibers(V){return [2,4,6].map(k=>{
 const P=[...sub(V.slice(0,k))].map(x=>ci[x]).filter(Boolean);
 return [P.filter(x=>!(x>>4)).length,P.filter(x=>!(x&15)).length,P.filter(x=>(x&15)===(x>>4)).length];
})}
const src=fibers([1,6,32,128,8,64]), dst=fibers([1,2,4,8,16,32]);
if(all!==15120||markCount!==336||orbitSizes.size!==7560||hit)throw Error("group check");
console.log({basis:f,points,group:all,markCount,orbit:orbitSizes.size,src,dst});
```
