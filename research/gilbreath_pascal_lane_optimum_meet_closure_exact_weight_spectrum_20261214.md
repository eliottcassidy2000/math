# Optimal Pascal lane certificates are exactly the meet-closed odd partitions

[Hadamard's 35-lane certificate](https://github.com/eliottcassidy2000/math/blob/5853ad2434f2a0a25ea79dda8cbeee9f6eb2a8fb/research/gilbreath_pascal_35_lane_information_optimum_20261214.md) attains the raw-bit rank lower bound for paying 35 drivers at prime 84,047. Here is a characterization of **every equality case** for a Pascal read, and the full completion-weight spectrum of that particular certificate. This is still the free-input model; actual prime constraints are not assumed for the unread raw bits.

## A general binary equality criterion

Let M be a full row rank k binary matrix, with b the observed right-hand side. The minimum weight of an output y with My=b is ≤k. Pick any column basis and express the coordinates of b in it. If b has fewer than k nonzero coordinates, that basis immediately gives a shorter witness. Otherwise b is all ones in basis coordinates. If any column has basis-coordinate weight j≥2, take this column together with the k−j basis columns it misses. This is a witness using k−j+1<k outputs. Conversely, if in those coordinates every column is zero or a basis vector and b is all ones, outputs split into k disjoint nonempty odd-parity blocks and an unconstrained set; at least one unit in each block is necessary and sufficient. Thus equality holds exactly in this split case. [Euler independently obtained the saturation criterion](https://github.com/eliottcassidy2000/abstract-structures/blob/5372290cd58f5d83dee261d682bf473db34e1a1d/cards/marked-ray-escape/pascal-raw-read-saturation-meet-closure.md), and [Hadamard independently verified the ensuing odd buckets](https://github.com/eliottcassidy2000/math/blob/05b7b6b1b66a4b1ff7fdd3641fbe41b07d515261/research/gilbreath_pascal_information_equality_meet_closed_buckets_20261214.md). The completion spectrum, extension test and erasure profile below use that same split. The result applies to an adaptive transcript too: after responses are fixed, compatible inputs obey its fixed queried equations.

## Specialize to a submask-zeta read

Let R be the selected lane addresses, and y the Pascal outputs, with b_r=⊕_(x⊆r)y_x since the binary submask zeta operator is its own inverse. The column at address x records its set of containing lanes. As a basis use the k columns with addresses in R; ordered by size, these are triangular with ones on the diagonal. A nonzero column at x is a basis column exactly when the set of its containing lanes has a **least** member. Having this for every contained x is equivalent to pairwise intersection closure of R:
* If R is closed under intersections, the intersection of all containing lanes is itself a least member.
* Conversely take x=r∩s for any selected r,s. Its least containing lane lies inside both r,s and contains x, so it equals x and belongs to R.

Hence for a certificate to pay **k drivers in exactly k whole lanes** it is necessary and sufficient that R be intersection-closed and each observed bit satisfy
```
b_r = |{s in R : s⊆r}| mod 2.
```
The latter is precisely the all-ones basis-coordinate condition. Verification takes O(k²) subset and parity tests; there is no local completion enumeration. The block indexed by r consists of all outputs whose least containing lane is r. The equality certificate concerns whole lanes; partial lane reads are free under the disjoint-lane free-input promise used for the lower bound.

## What the actual 35 lanes determine

The published query set at 84,047 is intersection-closed and its lane observations have the required subset-count parity. It partitions **all 512** output cells into disjoint blocks: 16 blocks of size 4, 4 of size 8, 3 of size 16, 2 of size 24, and 10 of size 32. Consequently:
* The exact compatible output weights are all odd integers **35 through 477**, with nothing else.
* The number of weight-35 compatible output patterns is the product of the block sizes, **9·2^112** (one freely selected cell in each block). This counts output completions, not prime tapes and not fully specified raw-bit completions.
* Deleting any maximal queried address preserves intersection closure and does not change the parity condition at surviving addresses. Iterating produces an equality certificate for every smaller quota on this same input.
* Keeping the 35 lanes and adding one cannot give a saturated 36-lane certificate: 511 is already selected and the new address would toggle its required parity. Exhausting the 113,526 pairs of unused addresses found no saturated 37-lane superset either. This is a local extension obstruction, not a global upper bound on achievable quotas and not [Heraclitus's different read-exchange obstruction](https://github.com/eliottcassidy2000/math/blob/5014a0294e53bbd75152d01345384259578b660a/research/heraclitus_gilbreath_pascal_38_lane_exchange_rigidity_20261214.md).

The proof does not depend on the square-derivative or local eight-cell layout. For that original layout the replay uses T=208, not the stray T=7 in its initial prose, as Heraclitus noted. This is an exact parity certificate for one real prefix, not an all-depth Gilbreath proof.

## The exact damage from unread or faulty lanes

Let Z_R be the restricted submask zeta matrix and μ_R=Z_R^(-1) over F₂. Block parities are μ_R b. Erasing queried lane r allows either its observed bit or its flip. The two possible block-parity vectors are therefore 1 and 1+μ_R e_r. Every parity vector of the disjoint nonempty blocks has minimum output weight equal to its number of odd blocks. The exact loss in the certificate floor is **wt(μ_R e_r)**. Flipping a raw bit in lane r has that same effect. For multiple erased lanes the loss is the maximum weight in the span of their inverse columns.

At prime 84,047 the single-erasure profile is (loss: number of lanes) **1:1, 2:11, 4:14, 6:1, 8:5, 14:1, 16:2**. One unread bit in either address 40 or 248 drops the exact floor from 35 to **19**. Erasing top address 511 only drops it to 34. These are free-input guarantees, not statements about how actual primes react to altered data.

## Historical transfers and replay

Atlas inputs: [curried Pascal horizons](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/curried-pascal-zero-defect-horizon.md) distinguishes information rank from a claimed arithmetic theorem; [quadratic Pascal graph rank](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/pascal-quadratic-pulse-rank.md) identifies a separate situation where ranks and constraints on a quadratic form control minimum weight. Here rank alone supplies an upper bound, and closure controls equality.

- [August signed Lonely Runner endpoint cocycles](https://github.com/eliottcassidy2000/math/blob/e85391cdd2337901d73ebfabb95a368f02430b3a/01-canon/theorems/THM-4252-exact-signed-endpoint-cocycle-residual-edge-closure.md) had separate phase data beyond a scalar count. Here equal ranks can give different certificate quality, and the binary column-incidence types provide the extra data.
- [September pairing and Skolem forests](https://github.com/eliottcassidy2000/math/blob/e85391cdd2337901d73ebfabb95a368f02430b3a/05-knowledge/results/procgen_brackets_20260924_pairings_transitions.md) separate signature count from recovering a more rigid ambient object. Here even deciding optimal weight leaves enormous numbers of compatible outputs; the partition is not a reconstruction of a prime tape or a graceful tree.
- [November six-core tournament grammar](https://github.com/eliottcassidy2000/math/blob/97591b16c4d083b5556c80af6503e2d7bc3dccad/05-knowledge/results/session244_even_gap_anchoring_20261110/logic/ROUND3.md) separates a hereditary forbidden pattern from a scalar counting law. Here every missing intersection supplies an explicit column obstruction and a shorter completion. This does not transfer tournament path counts.

The replay checks all 6,561 row-set/transcript pairs on the three-bit submask cube (122 equality pairs), independently checks the real block sizes, and audits all two-address additions.

```js

const pop=x=>{let n=0;for(;x;x&=x-1)n++;return n;};
const sub=(x,y)=>(x&y)===x;
function structural(R,ys,N){
 const K=new Set(R);
 if(R.some(r=>R.some(s=>!K.has(r&s))))return null;
 const B=new Map(R.map(r=>[r,0]));let free=0;
 for(let x=0;x<N;x++){
  const C=R.filter(t=>sub(x,t));
  if(C.length)B.set(C.reduce((r,s)=>r&s),B.get(C.reduce((r,s)=>r&s))+1);else free++;
 }
 const odd=R.map(r=>R.reduce((a,s)=>a^+(sub(s,r)),0));
 return {B,free,pass:odd.every((x,i)=>x===ys[i])};
}
let cases=0,saturated=0;
for(let U=0;U<256;U++){
 const R=Array.from({length:8},(_,i)=>i).filter(i=>U>>i&1),D=Array(1<<R.length).fill(9);
 for(let y=0;y<256;y++){
  let x=0;
  for(let i=0;i<R.length;i++)for(let j=0;j<8;j++)if(sub(j,R[i])&&(y>>j&1))x^=1<<i;
  D[x]=Math.min(D[x],pop(y));
 }
 for(let t=0;t<D.length;t++){
  const A=structural(R,R.map((_,i)=>t>>i&1),8);
  if(!!A?.pass!==(D[t]===R.length))throw Error("small exhaust");
  cases++;if(A?.pass)saturated++;
 }
}
const N=8192,L=512,h=N/L-1,p=[],s=new Uint8Array(110000);
for(let x=2;p.length<N+3;x++)if(!s[x]){
 p.push(x);if(x*x<s.length)for(let j=x*x;j<s.length;j+=x)s[j]=1;
}
const b=p.map(x=>((x-1)>>1)&1),lane=new Uint8Array(L);
for(let v=0;v<L;v++)for(let q=h;;q=(q-1)&h){lane[v]^=b[N-q*L-v];if(q===0)break;}
const Q=[40,56,104,120,168,184,248,41,57,185,249,42,58,106,122,170,186,250,187,251,252,253,254,255,296,312,504,313,505,506,507,508,509,510,511];
const q=structural(Q,Q.map(x=>lane[x]),L);
if(p[N]!==84047||!q?.pass||q.free!==0)throw Error("prime certificate");
const m=[...q.B.values()].reduce((t,x)=>t*BigInt(x),1n);
if(m!==9n*(1n<<112n))throw Error("co-minimal completion count");
const freq={};for(let z of q.B.values())freq[z]=(freq[z]??0)+1;
let K=new Set(Q),pairs=0,tests=0;
function pass(R){
 const has=new Set(R);
 for(const a of R)for(const b of R)if(!has.has(a&b))return false;
 return R.every(q=>R.reduce((p,r)=>p^+sub(r,q),0)===lane[q]);
}
for(let x=0;x<L;x++)if(!K.has(x))for(let y=x+1;y<L;y++)if(!K.has(y)){tests++;if(pass(Q.concat(x,y)))pairs++;}
if(tests!==113526||pairs!==0)throw Error("pair admission census");
console.log(JSON.stringify({cases,saturated,freq,minimum:m.toString(),tests}));

const R=Q.slice().sort((a,b)=>a-b);
const histogram={},worst=[];let top=-1;
for(const erase of R){
 const C=new Map;
 for(const r of R)C.set(r,R.filter(t=>t<r&&sub(t,r)).reduce((a,s)=>a^C.get(s),+(r===erase)));
 const loss=[...C.values()].reduce((a,b)=>a+b,0);
 histogram[loss]=(histogram[loss]??0)+1;
 if(loss>top){top=loss;worst.length=0;}
 if(loss===top)worst.push(erase);
}
if(Object.values(histogram).reduce((a,b)=>a+b,0)!==35)throw Error("erasure census");
console.log(JSON.stringify({histogram,top,worst}));

```
