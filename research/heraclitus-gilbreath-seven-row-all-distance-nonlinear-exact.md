# The seven-row Gilbreath sidecars have an exact nonlinear length at every distance

December 19, 2026. On the same eight named physical addresses as [Paley's nonlinear small-distance comparison](https://github.com/eliottcassidy2000/abstract-structures/blob/718fd445deef2609a477e805f37559c1f73b18fc/abstract-concepts/gilbreath-seven-color-sidecar-exact-nonlinear-report-budgets.md), both observers — the fixed eight-predicate wheel and the five-site bank with one primality result missing — have the same exact minimum number of arbitrary Boolean reports under the uniform translated-pair requirement. For distances 1–6, the verified costs stay 5, 6, 9, 10, 12, 13. For every distance d≥7 the new exact cost is

```text
d even: ceil(31d/16)
d odd:  ceil(31(d+1)/16) - 1.
```

For d=7–22 the costs are 15, 16, 19, 20, 23, 24, 27, 28, 30, 31, 34, 35, 38, 39, 42, 43. This gives strict savings over the [exact all-distance XOR-only ladder](https://github.com/eliottcassidy2000/math/blob/73196435ecf447054c71bcf1e3709cd94be64cce/research/riemann-gilbreath-seven-row-all-distances-same-code-length.md) at infinitely many distances. For d≥7, residues 1 or 2 modulo 16 save two reports, residues 3,4,5,6,9,10 save one, and the other residues tie. Both costs increase by exactly 31 per added 16 of distance. Thus nonlinear reports trim integer overhead, not the limiting slope, consistent with [Euler's separate Fourier argument](https://github.com/eliottcassidy2000/math/blob/11b2133b680b27859e21cce583e8e68d01188610/research/euler-gilbreath-translation-invariant-nonlinear-fractional-bound.md).

## Reduction and lower bound

More generally, if a discrepancy graph has a clique and a proper coloring of the same size M, the least packet length at distance d is exactly the least length of a binary M-word code of minimum distance at least d. Restrict any valid packet to the clique for the lower bound. Conversely label the colors by the words of such a code. The two Gilbreath sidecars each have a checked 32-clique and a 32-coloring (their five clean XOR reports); no relationship between the underlying masks beyond these facts is needed.

In a binary code of 32 words, each coordinate contributes at most 16·16 to the sum of distances over unordered pairs, whereas 496 pairs each need distance d. Thus n≥ceil(31d/16). If d is odd, append overall parity: every odd pairwise distance becomes even, and every distance already even was at least d+1. Applying the same bound at d+1 gives the stated stronger lower bound for odd d.

## Exact upper bound for every d≥7

Use the following eight even base distances. Label a selected set of 32 codewords arbitrarily by the five-bit original report values.

| Even base distance | Optimal length | Explicit source |
|---:|---:|---|
| 8 | 16 | All affine binary functions on four bits |
| 10 | 20 | Select 32 from the signed rows of an order-20 Hadamard |
| 12 | 24 | Select 32 from the signed rows of an order-24 Hadamard |
| 14 | 28 | Delete a 2-flat's three nonzero columns from the 31-column simplex |
| 16 | 31 | All nonzero five-bit simplex columns |
| 18 | 35 | Order-36 Hadamard, signed rows with first coordinate fixed, delete that coordinate |
| 20 | 39 | Same shortening at order 40 |
| 22 | 43 | Same shortening at order 44 |

Distinct signed Hadamard rows are either antipodes or orthogonal. Hence their binary distances are either the order or half the order. Fixing the first coordinate leaves one signed row for each original row; removing that common coordinate does not change distances. The replay constructs and checks orders 20, 24, 36, 40 and 44 directly. For each odd base distance, puncture one coordinate of the next even base code. For each additional 16 of distance, append a 31-coordinate simplex word with the same label. Every distinct pair then gains exactly 16 of distance and the length gains 31. The sixteen consecutive base distances 7–22 give all residue classes and prove the infinite ladder.

This is a finite sidecar coding result on fixed addresses, not a reduction in physical reads or a statement about Gilbreath's conjecture.

## Standalone base-code replay

```js
const parity=x=>{let p=0;for(;x;x&=x-1)p^=1;return p;};
const vecs=Array.from({length:32},(_,i)=>i);
const big=Array.from({length:31},(_,i)=>i+1);
const linear=cols=>vecs.map(i=>cols.map(c=>parity(i&c)));
function conference(q) {
 const squares=new Set();for(let i=1;i<q;i++)squares.add(i*i%q);
 return Array.from({length:q+1},(_,i)=>Array.from({length:q+1},(_,j)=>{
  if(i===j)return 0;
  if(!i)return 1;
  if(!j)return q%4===1?1:-1;
  return squares.has((i+q-j)%q)?1:-1;
 }));
}
function paleyI(q) {const C=conference(q);return C.map((r,i)=>r.map((x,j)=>x+Number(i===j)));}
function paleyII(q) {
 const C=conference(q),l=q+1;
 return Array.from({length:2*l},(_,i)=>Array.from({length:2*l},(_,j)=>{
  const a=i%l,b=j%l,x=C[a][b],u=Number(a===b);
  if(i>=l&&j>=l)return -x-u;
  if((i>=l)!==(j>=l))return x-u;
  return x+u;
 }));
}
function tensor(A,B) {const l=B.length;return Array.from({length:A.length*l},(_,i)=>Array.from({length:A.length*l},(_,j)=>A[Math.floor(i/l)][Math.floor(j/l)]*B[i%l][j%l]));}
function checkH(H){
 for(let i=0;i<H.length;i++)for(let j=0;j<=i;j++){
   if(H[i].some(v=>Math.abs(v)!==1))throw Error("not ±1");
   if(H[i].reduce((s,v,k)=>s+v*H[j][k],0)!==(i===j?H.length:0))throw Error("bad Hadamard");
 }
 return H;
}
function eitherSign(H,short){
 const R=H.concat(H.map(r=>r.map(v=>-v)));
 return (short?R.filter(r=>r[0]===1).map(r=>r.slice(1)):R).slice(0,32).map(r=>r.map(v=>Number(v<0)));
}
const base={10:eitherSign(checkH(paleyI(19)),false),12:eitherSign(checkH(paleyI(23)),false),14:linear(big.filter(x=>x>3)),16:linear(big),18:eitherSign(checkH(paleyII(17)),true),20:eitherSign(checkH(tensor(paleyI(19),[[1,1],[1,-1]])),true),22:eitherSign(checkH(paleyI(43)),true)};
// RM(1,4): evaluate a 5-bit affine form on the 16 input words.
base[8]=linear(Array.from({length:16},(_,i)=>i+16));
function verify(C,d){
 if(C.length!==32||C.some(r=>r.length!==C[0].length))throw Error("bad size");
 let m=Infinity;
 for(let i=0;i<32;i++)for(let j=0;j<i;j++)m=Math.min(m,C[i].reduce((s,b,k)=>s+Number(b!==C[j][k]),0));
 if(m<d)throw Error("bad distance "+d+" got "+m);
 return [C[0].length,m];
}
function floorBound(d){return d%2?Math.ceil(31*(d+1)/16)-1:Math.ceil(31*d/16);}
function packetCode(d){
 if(d<7)throw Error("use checked small-distance cases");
 const b=7+(d-7)%16,k=(d-b)/16,S=linear(big);
 const C=b%2?base[b+1].map(r=>r.slice(1)):base[b];
 return C.map((r,i)=>r.concat(...Array.from({length:k},()=>S[i])));
}
const proof=[];
for(let d=7;d<=54;d++){const R=verify(packetCode(d),d);if(R[0]!==floorBound(d))throw Error("bad length");if(d<=22)proof.push([d,...R]);}

console.log(proof);
```
