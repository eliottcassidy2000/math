# The original sixteen physical depths admit a perfect but necessarily earlier feedback finish

The cap-30 seam has 2^11 states. The [fixed-bank proof](https://github.com/eliottcassidy2000/math/blob/bb1c6708e48599c6bfa6bc2d2e9c3f87f237dc98/research/littlewood-gilbreath-wheel128-seam-clean-and-one-lie-read-budgets.md) supplies a particular 16-depth bank of distance three. Later [adaptive trees](https://github.com/eliottcassidy2000/math/blob/0681b0096de3308c1ae7de8351d6bec46773bb29/research/gilbreath-cap30-adaptive-seam-complete-mixed-fault-budgets.md) attain the optimal 15 taps, and a [different 16-depth pool](https://github.com/eliottcassidy2000/math/blob/14f76078ab3ed4faee978c98220d1c68ffe6096b/research/littlewood-gilbreath-cap30-one-feedback-bit-sharp-fifteen-taps.md) allows 14 fixed taps then one chosen tap.

Here **the original fixed bank also attains 15**, but it **cannot** delay feedback until the final tap. Exactly eight of its 560 thirteen-tap prefixes allow a perfect last-two-tap tree. None permits the last two taps to be picked together. This contrast holds with the hardware pool fixed; it is not a claim against the other pool.

## Why a reserve pair has a short test

The original bank has 16 tap masks of rank 11. Let C be the list of its distinct nonzero columns in a five-row parity-check matrix. Choose two physical depths to reserve, with columns a,b. Puncturing both amounts to pushing the other syndrome columns into the quotient by span(a,b). This is because a completion of the punctured word may choose exactly those two unused coordinates; their contributions are a,b.

At 15 taps, the binary sphere count is an equality: 2^11(15+1)=2^15. Thus every prefix transcript must have exactly its available future transcript weight. After 14 fixed probes, the quotient has dimension three. On syndrome zero there has to be exactly one clean candidate and no spent-lie candidate, since the final question can still be lied to. On each of the seven nonzero syndromes there must be two spent-lie candidates. Equivalently, the full bank column list must have **two columns in each coset** of span(a,b), including its zero coset. This is also sufficient: the two dirty candidates differ at two queried positions, and distance three for the entire bank guarantees at least one reserved tap distinguishes them. The original bank has **no** such reserve pair, checked over its 120 pairs. Orthogonally, this is exactly vanishing of its seven nontrivial Walsh characters orthogonal to the reserved plane, not simply a minimum-distance check.

## Exact prefix census and a concrete tree

For each first-stage set, originally queried in any order, record one representative transcript per syndrome. Other transcripts with that syndrome are translates by a seam vector; translating the candidate and reported parity bits preserves both which masks are available and where one lie can occur. Keep separate the clean candidate set A and spent set B. With r replies remaining the feasible transcript weight is (r+1)|A|+|B|. A perfect query must split this weight in half after updating the two sets. At a leaf exactly one message remains.

On the original bank the exact counts are:
```
fixed prefix length     perfect adaptive finishes   perfect finishes choosing all remaining taps in one batch
14                             0                                    0
13                             8                                    0
12                           154                                    0
```
An example of a viable 13-prefix is (30,46,52,69,77,94,104,106,110,116,120,122,126). The exact minimax recursion below delivers the two remaining taps for any received transcript. For a compact physical tree with only eleven fixed upfront taps use
```
basis depths: 30,46,52,69,77,94,104,106,110,116,122
dual seam masks: 1162,268,200,1431,1447,1152,768,672,1184,192,1024
tail node [depth, zero-child, one-child]:
[120,[126,[84,[118,0,0],[118,0,192]],[124,[118,0,1024],[84,268,200]]],
     [118,[124,[84,0,1431],[126,768,672]],[84,[126,1152,1184],[124,1447,1162]]]]
```
XOR the dual masks whose basis replies equal one to obtain the provisional seam vector. In the tree, subtract its predicted bit at every tapped depth (binary XOR); the leaf is the correction mask, to be XORed into that provisional vector. This tree uses only the named bank and never repeats a depth along a path. All 32,768 cases (each seam and each possible lie position, including no lie) pass. Independently the full 16-depth bank is minimum possible as an installed pool: a bank of distance at most two admits a joint one-lie transcript for two seams, even if probes are chosen adaptively from that bank.

The [flagged-erasure result](https://github.com/eliottcassidy2000/math/blob/8cafd9b4c25521be47355c3143eeee56fb5c4e40/research/gilbreath-cap30-adaptive-erasure-sharp-11-plus-s.md) explains when an erased tap may be discarded, while the [raw-versus-pooled result](https://github.com/eliottcassidy2000/math/blob/3c4e232622074d7f66f5212a1129fe51e0185c9e/research/gilbreath-swap-alias-bipartite-parity-and-one-lie-budgets.md) forbids assuming an arbitrary parity is physical. The [one-coordinate Pell period](https://github.com/eliottcassidy2000/math/blob/0a009edbc4551490c909273afb5fb9a2bd709694/research/collatz-pell-dyadic-one-coordinate-observer-periods.md) is an analogous distinction between a tape carrying enough information and a selected late read actually returning it. The present distinction is between installing enough physical taps and getting away with only one late feedback decision.

## Replay

The tap masks at D below are independently extracted from the literal 128-gap difference rows in the linked fixed-bank replay.

```js
const D=[30,46,52,69,77,84,94,104,106,110,116,118,120,122,124,126],M=[3,5,14,16,17,66,243,260,772,821,78,1118,452,1988,462,2047];
const p=x=>{let s=0;for(;x;x&=x-1)s^=1;return s};
const pc=x=>{let s=0;for(;x;x&=x-1)s++;return s};
const evals=M.map(m=>Array.from({length:2048},(_,x)=>p(m&x)));
function test(mask,n,batched){
 const B=[],C=[];for(let i=0;i<16;i++)(mask>>i&1?B:C).push(i);
 const S=[],R=new Int32Array(11),P=R.slice();
 for(let j=0;j<n;j++){let x=M[B[j]],y=1<<j;
  for(let i=10;i>=0;i--)if(x>>i&1){
   if(R[i]){x^=R[i];y^=P[i]}else{R[i]=x;P[i]=y;break;}
  }if(!x)S.push(y);
 }
 const q=15-n;
 if(2**S.length*(q+1)>16)return false;
 const reps=new Int32Array(1<<S.length).fill(-1);let left=reps.length;
 for(let y=0;y<1<<n&&left;y++){
  let z=0;S.forEach((a,i)=>z|=p(y&a)<<i);
  if(reps[z]<0){reps[z]=y;left--;}
 }
 const reads=Array.from({length:2048},(_,x)=>B.reduce((v,i,j)=>v|(evals[i][x]<<j),0));
 function solve(A,Bs,U,r){
  if(!r)return A.length+Bs.length===1;
  for(const i of C)if(U>>i&1){
   const a=[],b=[],c=[],d=[];
   for(const x of A)(evals[i][x]?b:a).push(x);
   for(const x of Bs)(evals[i][x]?d:c).push(x);
   c.push(...b);d.push(...a);
   if(r*a.length+c.length!==1<<(r-1))continue;
   const V=U^1<<i;if(solve(a,c,V,r-1)&&solve(b,d,V,r-1))return true;
  }return false;
 }
 for(const y of reps){
  const A=[],Bs=[];reads.forEach((s,x)=>{const z=s^y;if(!z)A.push(x);else if(!(z&(z-1)))Bs.push(x);});
  if((q+1)*A.length+Bs.length!==1<<q)return false;
  if(!batched){if(!solve(A,Bs,65535^mask,q))return false;continue}
  let ok=false;
  for(let V=(65535^mask);V;V=(V-1)&(65535^mask))if(pc(V)===q){
   const K=new Set();let nice=true;
   for(const x of A){let t=0;for(const i of C)if(V>>i&1)t|=evals[i][x]<<i;
    for(const y of [t,...C.filter(i=>V>>i&1).map(i=>t^(1<<i))]){
      if(K.has(y))nice=false;K.add(y);
    }
   }
   for(const x of Bs){let t=0;for(const i of C)if(V>>i&1)t|=evals[i][x]<<i;
    if(K.has(t))nice=false;K.add(t);
   }
   if(nice){ok=true;break;}
  }if(!ok)return false;
 }return true;
}
const counts=[];
for(const n of [14,13,12]){let a=0,b=0;for(let i=0;i<65536;i++)if(pc(i)===n&&test(i,n,false)){
 a++;if(test(i,n,true))b++;
}counts.push([a,b]);}
if(JSON.stringify(counts)!=="[[0,0],[8,0],[154,0]]")throw Error("prefix census");
const T={"basis":[30,46,52,69,77,94,104,106,110,116,122],"masks":[3,5,14,16,17,243,260,772,821,78,1988],"dual":[1162,268,200,1431,1447,1152,768,672,1184,192,1024],"tree":[120,[126,[84,[118,0,0],[118,0,192]],[124,[118,0,1024],[84,268,200]]],[118,[124,[84,0,1431],[126,768,672]],[84,[126,1152,1184],[124,1447,1162]]]]};
for(let x=0;x<2048;x++)for(let lie=-1;lie<15;lie++){
 let y=0;T.masks.forEach((m,j)=>{if(p(m&x)^Number(lie===j))y^=T.dual[j];});
 let z=T.tree,used=new Set(T.basis);
 for(let j=11;j<15;j++){
  const [d,a,b]=z,m=M[D.indexOf(d)];
  if(used.has(d))throw Error("repeat");used.add(d);
  z=(p(m&(x^y))^Number(lie===j))?b:a;
 }
 if((y^z)!==x)throw Error("lie decoding");
}
```
