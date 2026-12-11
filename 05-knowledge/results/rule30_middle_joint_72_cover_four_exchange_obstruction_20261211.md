# Four-exchange obstruction for the 72-start middle Rule 30 cover

The [two-orbit 72-start witness](https://github.com/eliottcassidy2000/math/commit/bdd0f14078074e5f0dee88a1f74cfdb999f49e6b) is not just irredundant. Any strictly smaller joint cover must **remove at least five starts from this witness**, no matter which new starts it uses. There are exactly **16 one-for-one exchanges** that preserve the cover. This is a local obstruction around a specified witness, not a global lower bound of 72; the interval 70–72 remains.

Work in normalized start coordinates (multiplication by 181 modulo 255). The constraints are the 510 tagged residues in two copies of the clock. A start covers four residues in copy zero with offsets $0,1,2,62$, and six in copy one with offsets $181\{20,41,68,169,175,183\}\bmod 255$. Tags matter: overlap of the two uncovered residue sets does not combine their obligations. For a fixed start, the number of constraints it alone covers can run from one to eight; the exact counts by private-set size are \((4,6,9,10,13,19,10,1)\). On removing just one start, its private set is the entire repair obligation, giving the 16 swaps directly.

For deeper exchanges take each deletion set of size $d=1,2,3,4$, recompute the residues with no remaining cover, and search for at most $d-1$ starts outside the original bank. Original starts may be forbidden at this stage without loss: the deletion set of a final bank is precisely the original starts absent from it. If any obligation remains, every repair must select at least one start in its inverse incidence list. Branch on the shortest such list and recurse on the remaining obligations. Prune if even the best option for that list, followed by ten newly covered tags per remaining start, cannot cover all the missing tags. This is an exhaustive finite test, not a failed heuristic search. The four deletion counts are 72, 2,556, 59,640 and 1,028,790.

A consequence is that each of the 16 one-swap neighbors is itself immune to a net improvement that removes at most three of its starts. Otherwise the improving set would lack at most four members of the original bank. In particular, taking a valid one-for-one move first and then looking for up to three deletions is not a way out of this neighborhood. No proper-period constraint is needed.

The methodological connection is the archived [marked observer packing](https://github.com/eliottcassidy2000/math/commit/56b17b2b511bc516d0a91254eac22208c7912a02): keep the readout tags until the last step. Here it lets the same repair search apply without modification when the two killer sets overlap as untagged residues.

## Exact JavaScript replay

```js
const A=[0,3,7,11,15,18,21,22,26,30,32,36,39,43,47,51,55,58,62,66,70,74,77,81,85,89,93,95,96,99,102,106,110,114,117,121,125,129,133,136,140,144,148,152,154,159,161,165,169,173,176,180,184,188,192,195,199,203,207,211,215,218,222,224,228,232,235,239,243,247,251,254];
const n=255,K=[[0,1,2,62],[20,41,68,169,175,183].map(x=>181*x%n)];
const sets=Array.from({length:n},(_,x)=>K.flatMap((a,j)=>a.map(y=>j*n+(x+y)%n)));
const inv=Array.from({length:2*n},(_,y)=>K[Math.floor(y/n)].map(x=>(y%n-x+n)%n));
const used=new Uint8Array(n),C=new Int16Array(2*n),U=new Set();
for(const x of A){used[x]=1;for(const y of sets[x])C[y]++;}
if(C.includes(0)||A.length!==72)throw Error("initial cover");
const histogram=Array(9).fill(0), swaps=[];
for(const x of A){
 const P=sets[x].filter(y=>C[y]===1);histogram[P.length]++;
 for(let y=0;y<n;y++)if(!used[y]&&P.every(z=>sets[y].includes(z)))swaps.push([x,y]);
}
if(histogram.join()!=="0,4,6,9,10,13,19,10,1"||swaps.length!==16)throw Error("one-swap census");
function put(x){for(const j of sets[x])if(!C[j]++)U.delete(j);}
function drop(x){for(const j of sets[x])if(!--C[j])U.add(j);}
function fix(d){
 if(!U.size)return true;
 if(!d||U.size>10*d)return false;
 let best=null;
 for(const y of U){
  const cand=inv[y].filter(x=>!used[x]);
  if(!cand.length)return false;
  if(!best||cand.length<best.length)best=cand;
 }
 let cap=0;
 for(const x of best){let cnt=0;for(const y of sets[x])if(!C[y])cnt++;cap=Math.max(cap,cnt);}
 if(U.size>cap+10*(d-1))return false;
 for(const x of best){used[x]=1;put(x);if(fix(d-1))return true;drop(x);used[x]=0;}
 return false;
}
let visits=0;
function split(j,d,depth){
 if(!d){visits++;return fix(depth-1);}
 for(let i=j;i<=A.length-d;i++){
  const x=A[i];drop(x); // Starts originally in A remain unavailable to the add step.
  if(split(i+1,d-1,depth))return true;put(x);
 }
 return false;
}
const counts=[];
for(let d=1;d<=4;d++){
 visits=0;if(split(0,d,d))throw Error("improvement found");
 counts.push(visits);
}
if(counts.join()!=="72,2556,59640,1028790")throw Error("deletion count");
console.log({counts,histogram,swaps});
```
