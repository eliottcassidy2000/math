# Exactly two fixed signed comparison bits at Gilbreath width thirteen

**Sharp fixed bank:** report the binary answers to **(g_4<g_8)** and **(g_5<g_9)**. Given both pinned four-gap ends and the directed four-gram inventory, these bits recover the first leading-one failure depth of an all-prime-wheel-admissible positive half-gap word of length 13. The two candidates may use different starts at every prime. [One fixed comparison fails even with ties as a third possible answer](https://github.com/eliottcassidy2000/math/blob/22941764a9ae2eebdcbfc4c055f83e8b8eea30f2/research/gilbreath-width-thirteen-no-universal-signed-gap-comparison.md), and [one bit suffices when selected from the record](https://github.com/eliottcassidy2000/math/blob/5e1e3480e582064b4d81a8c0e51fbb7e7b9a0385/research/gilbreath-width-thirteen-one-record-chosen-comparison.md). This closes the fixed 2–3 bracket in [Shannon's analysis](https://github.com/eliottcassidy2000/math/blob/a718387ce103ab3438f9fa99abaab6d003eb49ab/research/gilbreath-fourgram-one-record-chosen-comparison-and-fixed-three.md). It does not show that any competing tapes occur as actual consecutive prime gaps.

The difference is to impose the small wheels **after** assigning the numerical letters forced into bounded order slots, not only before ordering the letters. For example one formal case would need an unassigned letter between the fixed values 8 and 10. There is just one such integer, so this condition constrains its residues at *all* primes simultaneously. Treating this slot as independent at each prime creates spurious counterexamples to the two-probe bank.

Take Shannon's 36 first-hit patterns, including the literal values of their assigned letters. Each numerical realization induces a strict order of its distinct letters. Enumerate those orders; for all positions below the last known letter, enumerate the integer values allowed in that order, assigning the **same integers** before all modular tests. Forced intervals are finite. For letters above the largest fixed value, leave the residues unconstrained and allow separate choices modulo each prime; this is a relaxation, which cannot remove a real pair. The surviving order profiles give 45 distinct distinguishing masks among the listed binary comparisons. Every one includes at least one of the two reads above. The argument bounds no unknown gap above the largest fixed letter.

## Exact replay

Use the first JavaScript block in [Shannon's pinned report](https://github.com/eliottcassidy2000/math/blob/a718387ce103ab3438f9fa99abaab6d003eb49ab/research/gilbreath-fourgram-one-record-chosen-comparison-and-fixed-three.md), replacing its final `return [merged.size,keep.size];` with `return [...keep.values()];` and call that result `K`. Feed K to the function below. Slots in its output are zero-based, and -1 is strict less-than. The first result is 45; the zero-failure entries include `[0,[3,7,-1],[4,8,-1],[]]`.

```js
function comparisonBanks(K){
function perm(a){return a.length?a.flatMap((v,i)=>perm(a.filter((_,j)=>j!==i)).map(p=>[v,...p])):[[]]}
const Q=[];for(let i=0;i<13;i++)for(let j=i+1;j<13;j++)for(let d of [1,-1,0])Q.push([i,j,d]);
const M=new Map();
for(const [a,b,V,j] of K)for(const o of perm(V.map((_,i)=>i))){
 const fixed=o.map((x,i)=>[V[x],i]).filter(z=>z[0]!=null);
 if(fixed[0][0]-1<fixed[0][1]||fixed.some(([v,i],l)=>l&&v-fixed[l-1][0]<i-fixed[l-1][1]))continue;
 let rank=V.map((_,i)=>o.indexOf(i)), mask=0n;
 for(let k=0;k<Q.length;k++){let [i,j,d]=Q[k];if((Math.sign(rank[a[i]]-rank[a[j]])===d)!==(Math.sign(rank[b[i]]-rank[b[j]])===d))mask|=1n<<BigInt(k);}
 const Z=V.slice();
 function candidates(i,lower){
  if(i===o.length||!o.slice(i).some(k=>V[k]!=null)){
    if(![3,5,7,11,13].every(p=>wheel(p)))return;
    const w=[a,b,Z.slice(),o];if(!M.has(mask))M.set(mask,[]);M.get(mask).push(w); return;
  }
  const k=o[i];if(V[k]!=null){if(V[k]>lower)candidates(i+1,V[k]);return;}
  const upper=V[o.slice(i+1).find(k=>V[k]!=null)];for(let x=lower+1;x<upper;x++){Z[k]=x;candidates(i+1,x)}Z[k]=null;
 }
 function wheel(p){
  const R=Z.map(x=>x==null?-1:x%p);function ok(w){let t=0,h=1;for(let x of w){t=(t+R[x])%p;h|=1<<t;}return h!==(1<<p)-1}
  function rec(i){if(i===R.length)return ok(a)&&ok(b);if(R[i]>=0)return rec(i+1);for(let r=0;r<p;r++){R[i]=r;if(rec(i+1)){R[i]=-1;return true}}R[i]=-1;return false}
  return rec(0);
 }
 candidates(0,0);
}
const best=[];for(let i=0;i<Q.length;i++)for(let j=i+1;j<Q.length;j++){let mask=(1n<<BigInt(i))|(1n<<BigInt(j)),bad=[...M.keys()].filter(m=>!(m&mask));best.push([bad.length,i,j]);}
best.sort((a,b)=>a[0]-b[0]);return [M.size,best.slice(0,16).map(([z,i,j])=>[z,Q[i],Q[j],[...M].filter(([m])=>!(m&((1n<<BigInt(i))|(1n<<BigInt(j))))).flatMap(w=>w[1])])];
}
```
