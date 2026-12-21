# Exact noisy budgets when both face and anchor reads can fail

Extend [Hadamard's integral face and anchor classification](https://github.com/eliottcassidy2000/math/commit/c9978dcf3ec31dd90e11ff3316ee4cec75c0c0c8) and [Euler's erasure budget with the face data trusted](https://github.com/eliottcassidy2000/math/commit/3fc89abf0af5a40d9e9a54340e5232e1af3e597a). Here the physical bank consists of eight individual cube vertex values and the six signed face differences. Any distinct chosen measurement, including a face, can be lost or misreported. No other linear combinations or rereads are allowed.

For e silent wrong values and r known erasures, write q=2e+r+1. Exact minimum fixed budget:
```
required distance q         1   2   3   4   ≥5
over Q / valid integer data 8   9  13  14   impossible
over fields of odd char     8   9  13  14   impossible
over F₂                     8  10  13  14   impossible
```
The gap at one erasure is the joint analogue of the parity-tetrahedron seam. Over the integers, recovering from a determinant-2 minor here means unique exact decoding of valid integer reports, not an integral-linear inverse on arbitrary reports.

## Distance-three and distance-four bounds without a search

Use vertex coordinates f(x) and on each face the signed alternating combination of its four vertices. The full bank has distance four. If at least four vertices differ this is immediate. A change at one vertex hits its three incident faces. Two changed vertices have at most two common faces, so at least two faces see exactly one of them. For three changed vertices, vanishing of all face differences would make f affine; a nonzero affine function on a binary cube has at least four nonzero values over any field (pair along a nonzero coefficient, or it is constant). A single changed vertex attains weight four.

Every *pair of physical reads* can both belong to some weight-four word:
- Two vertices: if they share a coordinate value, use the affine indicator of that face. For antipodes, use an affine function supported on the four vertices where two selected coordinates agree, or where they disagree, whichever contains the antipodes.
- Two intersecting faces: change one vertex of their intersection. For opposite faces, use a pair of adjacent vertices on the edge normal to those faces, with both changed by the same amount. The two shared faces cancel.
- A vertex and a face containing it: change that vertex alone. Otherwise use the same adjacent-pair change along the normal starting at that vertex.

Thus omitting any two reads destroys distance three. With one omitted read the original distance-four bound loses at most one. Every individual read belongs to a weight-four word, so no proper subbank has distance four. The usual distance criterion then gives the exact mixed-fault budget.

## One erasure, with face data also at risk

The lower bound nine is dimension. Label vertices by integers 0,…,7 in binary, then face reads 8,…,13 by (coordinate 0 lower, coordinate 0 upper, coordinate 1 lower, and so on). The nine reads
```
1,2,4,6,7,8,9,10,12
```
give determinants −1,−1,1,2,1,−2,−1,1,−1 after deleting one read in the indicated order. Each is invertible over Q and every odd-characteristic field. A direct check uses row e_v for a vertex and ±1 on the four places of a face, sign (−1) to the sum of its two free bits.

Over F₂, a nine-read distance-two bank would be a full circuit, so its nine rows would sum to zero and no proper subcollection would. At least four reads must be vertices, because the face rows kill the four-dimensional affine subspace. The sum of any set of face rows is an affine indicator in the vertex-coordinate dual space over F₂, hence has weight 0,4 or 8. Thus the number of vertex rows in a nine-read circuit can only be 4 or 8. Eight vertex rows cannot cancel one face. With four vertex rows and five faces the face sum is the face opposite the omitted face (all six faces sum to the all-ones vector). That opposite face is itself present, creating a proper five-row dependence with the four vertices, a contradiction. Ten suffice: take all eight vertices and an opposite pair of faces. A lost face leaves all vertices; a lost vertex lies on exactly one of the two faces, and the other three terms on that face recover it. Clean recovery needs just the eight vertices.

This encodes the known eight-plane coefficients under the numerical face model. It does not recover an unknown residue class or supply a complementary Gysin image.

## Feedback gives 9 for one erasure and exactly 12 for one binary lie

For one erasure in any coefficient field, query the eight vertices, then if one is missing query an incident face. This takes nine reads; eight cannot suffice if the first one is erased. Over F₂, one silent wrong bit needs at least twelve reads even with feedback. Pad any tree of depth eleven to exactly eleven (with unused physical probes). Each of the 256 messages requires twelve distinct response strings, with either no lie or the lie at any one query. These sets must be disjoint; 256·12>2¹¹.

Twelve are achievable. The complete adaptive decoder below searches binary candidate states (A: no discrepancy so far; B: one discrepancy). The response 0 changes them to (A∩Q₀,(B∩Q₀)∪(A∩Q₁)), and likewise for 1. A branch containing a single candidate ends; otherwise try any remaining physical read. The safe pruning weight with k reads remaining is (k+1)|A|+|B|. A successful root result *constructs* the policy: in each state store the accepted query i, then follow the actual answer. No query is reused.
```js
const mask=Array.from({length:8},(_,i)=>1<<i);
for(let k=0;k<3;k++)for(let a=0;a<2;a++){
 let m=0;for(let i=0;i<8;i++)if(((i>>k)&1)===a)m|=1<<i;mask.push(m);
}
const pop=new Uint8Array(256);
for(let i=1;i<256;i++)pop[i]=pop[i>>1]+(i&1);
const Z=(1n<<256n)-1n;
const p=mask.map(m=>{let x=0n;for(let i=0;i<256;i++)if(pop[i&m]&1)x|=1n<<BigInt(i);return x});
function cnt(x){let n=0;while(x){n+=pop[Number(x&255n)];x>>=8n}return n}
const memo=new Map(),policy=new Map();
function can(av,a,b,k){
 const c=a|b;if(!(c&(c-1n)))return true;
 if(k<=0||cnt(a)*(k+1)+cnt(b)>2**k)return false;
 const key=[av,a,b,k].join('/');if(memo.has(key))return memo.get(key);
 const cand=[];
 for(let w=av;w;w&=w-1){
  const i=Math.log2(w&-w),y=p[i],n=Z^y;
  const ay=a&y,an=a&n,by=(b&y)|an,bn=(b&n)|ay;
  const w0=k*cnt(an)+cnt(bn),w1=k*cnt(ay)+cnt(by);
  if(Math.max(w0,w1)<=2**(k-1))cand.push([Math.max(w0,w1),i,an,bn,ay,by,w0,w1]);
 }
 cand.sort((x,y)=>x[0]-y[0]);
 for(const [_,i,an,bn,ay,by,w0,w1] of cand){
  const n=av^(1<<i);
  if(w0>=w1 ? can(n,an,bn,k-1)&&can(n,ay,by,k-1)
            : can(n,ay,by,k-1)&&can(n,an,bn,k-1)){
   memo.set(key,true);policy.set(key,i);return true;
  }
 }
 memo.set(key,false);return false;
}
if(!can(16383,Z,0n,12))throw Error("no policy");
for(let x=0;x<256;x++)for(let lie=-1;lie<12;lie++){
 let av=16383,a=Z,b=0n,k=12;
 while((a|b)&((a|b)-1n)){
  const i=policy.get([av,a,b,k].join('/'));
  if(i===undefined || !(av>>i&1))throw Error("policy");
  const y=(pop[x&mask[i]]&1)^+(12-k===lie);
  const yes=y?p[i]:Z^p[i], no=Z^yes;
  b=(b&yes)|(a&no);a&=yes;av^=1<<i;k--;
 }
 if((a|b)!==1n<<BigInt(x))throw Error([x,lie]);
}
```
This adaptive one-lie assertion is binary only. The fixed table above also covers valid integer or rational reports.
