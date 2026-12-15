# Exact positive split-line packing with self-node visits

Extend the [all-mixed positive packing test](https://github.com/eliottcassidy2000/math/blob/a35e93704fb0b1b87624e640805ed55b4bd753ec/research/determinant-cover-positive-ferrers-read-semigroup.md) to self-node visits on both branches. The [joint lattice](https://github.com/eliottcassidy2000/math/blob/bce0077f3824897f04fb1161de459a80de9ae7f5/research/ramanujan_det_cover_joint_sheet_self_node_pairing_lattice.md) allows subtraction. The positive packing uses a fixed menu of **256** binary row signatures and one interval per selected row. This is a test for positive sums of transported split-line classes, not effectivity on the pinned surface.

## Input and exact test

Let X and Y be the three self-type stocks, indexed by nonzero labels in F₂², and M the four mixed-type stocks indexed by all labels. Their total counts have sum X = sum Y = K and sum M = 12h−2K, for h rows. Prescribe each row's three sheet bits w, or only the three sheet totals. For a word w, write r for its two relative bits, (w₀⊕w₁,w₀⊕w₂). By the [geometric allocation and sheet rules](https://github.com/eliottcassidy2000/math/blob/364861d6af534be0dbc11cd4bc86a926d9eb7c4d/research/eight-plane-determinant-cover-self-node-split-test-lines.md), a line takes k visits from each self family and 12−2k mixed visits; the XOR of the labels of all visits must be r. Once the allocation obeys that parity, precisely the two complementary orientations are available.

For each row choose three binary support masks for the odd multiplicities, one per family. Let their sizes be a,b,c in X,Y,M order. Keep exactly masks satisfying a≡b mod 2 and c even. Each such triple statically reserves a copy of each selected label, and the XOR of its labels must match the requested r. Its admissible self count is
```
k ∈ { L, L+2, …, U },
L = max(a,b),
U = largest integer ≤ (12−c)/2 congruent to L modulo 2.
```
For this twelve-slot model L≤U always. Parity splits the menu in half twice, so the ten binary columns give 2^10/4=256 admissible masks before the requested XOR is imposed.

The choices are feasible **if and only if** the sum of reserved masks fits componentwise in the stocks, leaves an even residual in every column, and the total K belongs to the step-two interval from sum L to sum U. If only sheet totals are given, choose a sheet word with each mask so that the three positive column sums match. These conditions yield a finite-state search: after each row retain the ten used quantities and the two accumulated interval endpoints (also the three sheet totals if not prescribed per row). Every state variable is O(h); no enumeration of full nonnegative allocations is needed in each row.

Necessity is immediate by taking each actual row modulo two. Conversely, sums of step-two intervals have no gaps of the right parity. Choose the k values accordingly. In each of the three families, the unused stock now comprises identical-label pairs, and every row has a nonnegative even capacity in that family. Total capacity equals supply separately in X,Y,M. Fill the capacities by distributing the pairs arbitrarily in each family. This preserves the row masks and their parity checks. The source construction realizes each full allocation and the deck choice gives its requested word. This explains why merely checking total degree and aggregate sheet parities cannot prove positive assembly.

## A strict obstruction using all ten labels

Take h=6, X=Y=(32,1,1) in label order (1,2,3), and M=(1,1,1,1) in order (0,1,2,3). The requested sheet totals (0,6,0) satisfy the two relative parities and the ordinary positivity box; all node stocks are positive. Every requested word is (0,1,0), of relative label 1. At most two rows can use any mixed visits, since a mixed count is even and there are only four mixed visits total. Each of the remaining at least four rows has k=6. In such a row, starting with label 1 everywhere gives XOR zero. Replacing a label 1 by a 2 toggles 3, and replacing a 1 by a 3 toggles 2. To obtain 1 it needs an odd number of each of the scarce labels 2 and 3. There are only two of each across the two self families, a contradiction. The same stock realizes (0,0,0): use five rows with k=6 and one with k=4, put all four mixed labels in the last row, and match the X and Y allocations row by row. This shows a positive packing obstruction, not a hole in the rational cone or a new geometric saturation obstruction.

## Replay

For 3,500 two-row fixtures (true rows, word-total mutations, and within-family stock mutations), the mask test agrees with direct enumeration of every split of stock in the first row. Exactly 1,963 are feasible. In the replay, all fixtures already satisfy the two degree budgets.

```js
const A=[1,2,3,1,2,3,0,1,2,3], W=Array.from({length:8},(_,j)=>[j&1,j>>1&1,j>>2&1]),rel=w=>(w[0]^w[1])+2*(w[0]^w[2]);
const xor=x=>x.reduce((s,v,i)=>s^((v%2)*A[i]),0);
const add=(a,b)=>a.map((x,i)=>x+b[i]);
function row(k){
 const x=Array(10).fill(0);for(let j=0;j<k;j++){x[rnd(3)]++;x[3+rnd(3)]++}for(let j=0;j<12-2*k;j++)x[6+rnd(4)]++;
 const ws=W.filter(y=>rel(y)===xor(x));return x.concat(ws[rnd(2)]);
}
const p=[]; for(let mask=0;mask<1024;mask++){
 const v=A.map((_,i)=>(mask>>i)&1), a=v.slice(0,3).reduce((x,y)=>x+y), b=v.slice(3,6).reduce((x,y)=>x+y), c=v.slice(6).reduce((x,y)=>x+y);
 if((a^b)&1||c&1)continue;
 const lo=Math.max(a,b);let hi=(12-c)/2;if((hi-lo)&1)hi--;
 if(lo<=hi)p.push({v,a,b,c,lo,hi,r:xor(v)});
}
const pats=Array.from({length:4},(_,j)=>p.filter(x=>x.r===j));
function check2(x){
 const n=x.slice(0,10), K=x[0]+x[1]+x[2], y=x.slice(10);
 for(const w of W){const u=y.map((a,i)=>a-w[i]);if(u.some(t=>t<0||t>1))continue;
 for(const a of pats[rel(w)]){if(a.v.some((v,i)=>v>n[i]))continue;
 for(const b of pats[rel(u)]){
 if(K<a.lo+b.lo||K>a.hi+b.hi||((K-a.lo-b.lo)&1))continue;
 if(n.every((v,i)=>v>=a.v[i]+b.v[i]&&((v-a.v[i]-b.v[i])&1)===0))return true;
 }}}
 return false;
}
let s=35675;function rnd(n){s=(Math.imul(s,1664525)+1013904223)>>>0;s^=s>>>13;s>>>=0;return Math.floor(s/4294967296*n)}
function brute2(x){
 const y=x.slice(10),r=Array(10).fill(0);
 function walk(i){if(i===10){
  const a=r[0]+r[1]+r[2],b=r[3]+r[4]+r[5],c=r[6]+r[7]+r[8]+r[9];if(a!==b||2*a+c!==12)return false;
  const t=x.slice(0,10).map((z,j)=>z-r[j]);return W.some(w=>rel(w)===xor(r)&&w.every((v,j)=>y[j]-v>=0&&y[j]-v<=1)&&rel(y.map((v,j)=>v-w[j]))===xor(t));
 }
 for(let j=0;j<=x[i];j++){r[i]=j;if(walk(i+1))return true;}return false;
 }return walk(0);
}
let hits=0;
for(let i=0;i<3500;i++){
 const x=add(row(rnd(7)),row(rnd(7)));
 if(i%3===0){for(let j=10;j<13;j++)x[j]=rnd(3)}
 if(i%3===1){const g=rnd(3),start=[0,3,6][g],sz=g===2?4:3,a=start+rnd(sz),b=start+rnd(sz);if(x[a]){x[a]--;x[b]++;}}
 const ok=check2(x);if(ok!==brute2(x))throw Error(JSON.stringify(x));hits+=+ok;
}
if(hits!==1963||p.length!==256)throw Error("replay counts");
```
