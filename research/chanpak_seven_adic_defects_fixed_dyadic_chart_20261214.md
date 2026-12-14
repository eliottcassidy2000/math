# A single tournament changes every seven-adic defect without changing its dyadic chart

The [Fano seam bank](https://github.com/eliottcassidy2000/math/blob/b657fa5ecec660b4bca594a40cdc0d837a64ef60/research/chanpak_fano_start_bank_universal_mod_seven_gluing_defects_20261214.md) lifts to an exact two-place statement. The input counts are authentic Hamilton-path starting counts, not externally assigned weights.

**Theorem.** Let p≥2, a,b≥1, D=7^(a−1), and L=7p−2−b. Suppose
`D floor(L/(3D)) ≥ 2p−3`.
On the 7p-vertex tournament formed by reversing just the endpoint arc of the ordered spine, fix the endpoint labels. For every augmentation-zero vector δ modulo 7^a on the p seven-slot fibers, two labelings have coarse count difference δ modulo 7^a, while their **full starting-count vectors agree slotwise modulo 2^b**. Both have exactly 1+2^(7p−2) Hamilton paths. The optimal transposition cost remains p−z(δ), where z is the largest number of zero-sum blocks modulo 7^a. Its worst value is p−ceil(p/7^a).

In particular, p≥3D permits b=p−3D+1: L−(3D−1)=6p−2, and the left side of the inequality is at least (L−(3D−1))/3. Thus a growing dyadic precision can be pinned while the odd target ranges independently. For example p=101 permits a=2 and b=81.

**Proof.** The endpoint counts are 1,1; the interior counts are 2^e for 0≤e≤7p−3. Reserve the endpoints and all interior e<b, and use only the remaining L counts for exchanges. Every exchange is invisible modulo 2^b at every slot, not just after summation. By the binomial theorem, v₇(8^k−1)=1+v₇(k) for k≥1 (raise by 7 one step at a time, and powers prime to 7 preserve the valuation). Thus the multiplicative order of 2 modulo 7^a is 3D: reduction modulo 7 forces the exponent to be a multiple of 3, and the valuation gives the rest. A complete period of consecutive exponents enumerates once each all the lifts of 1,2,4 modulo 7.

For any nonzero requested transfer d modulo 7^a there is a matching of at least D disjoint physical pairs with ordered difference d inside one full period. If 7 does not divide d, the six ordered nonzero differences of 1,2,4 modulo 7 are all distinct. The unique ordered residue pair determines two distinct classes of size D, and translation by d matches them bijectively. If 7 divides d, translation by d within each class partitions it into odd cycles of a common length q≥7, the additive order of d. Across three classes this gives 3D(q−1)/(2q) disjoint adjacent pairs, at least D. Orient each pair so its difference is d.

Use a maximal zero-sum partition and route partial-sum transfers along a chain in each block, as in the mod-seven bank. The partial sums along every proper prefix are nonzero because the partition is maximal. The fixed-transfer matching on the full periods in the stock has at least 2p−3 pairs. Previously assigned swaps use at most 2(p−2) vertices and therefore cannot hit every pair in the matching. Greedy allocation succeeds. Place the selected vertices in their respective fibers (at most two per fiber), then fill unused slots with all unswapped counts, including the two endpoints at their reserved slots (choose slots outside the chain allocation). The disjoint transpositions telescope to δ. Conversely, the connected components of any transposition graph conserve coarse counts, so at least p−z(δ) transpositions are necessary. Minimal nonempty zero-sum lists in a cyclic group of order M have length at most M by repeated partial sums; the worst-case example is p−1 copies of 1 and one entry 1−p modulo M. This proves the exact maximum for M=7^a.

**Limit of this construction.** For a≥2, a one-swap defect (7^(a−1),−7^(a−1),0,…) preserving the dyadic chart requires two different exponents within the exchange stock whose distance is at least 3·7^(a−2), by the same valuation. In particular it cannot be achieved in one swap if L−1 is smaller. No claim of optimal width is made.

**Rule 90 and gluing.** Every fixed integral stencil (including z+z⁻¹) inherits the dyadic agreement at every time; modulo 2 these are exactly the two identical Rule 90 histories. Yet the modular difference of the fiber sums can be arbitrary subject to augmentation. Higher odd digits measure the difference between *two genuine coarse charts*; the intrinsic gluing congruence for the coarse and fine pieces of the sevenfold integral ring still has modulus 7, not 7^a. This does not produce a compatible chart at arbitrary ordinary Chan–Pak count, a global Frobenius action, an absolute shtuka, or a proof of Proth–Gilbreath.

## Replay

The replay uses 336 reproducible target vectors at a=1–4, verifies the full starting-count budget in exact integers, and compares chart differences mod 7^a and 2^b. It uses a single chain rather than optimizing the partition.

```js
function replay(){
let checks=0,seed=241;
const rand=m=>{seed=(Math.imul(seed,1664525)+1013904223)>>>0;return seed%m;};
for(let a=1;a<=4;a++){
 const D=7**(a-1),M=7*D,T=3*D,mod=x=>((x%M)+M)%M;
 for(const p of [...new Set([2,3,4,5,9,16,3*D,3*D+1,4*D,5*D])]){
  const b=p>=3*D?p-3*D+1:1, L=7*p-2-b;
  if(Math.floor(L/T)*D<2*p-3)continue;
  const x=[];for(let i=0,r=Number((1n<<BigInt(b))%BigInt(M));i<L;i++,r=r*2%M)x.push(r);
  const by=Array.from({length:M},()=>[]);x.forEach((v,i)=>by[v].push(i));
  for(let trial=0;trial<16;trial++){
   const d=Array.from({length:p-1},()=>trial%3===0?1:rand(M));d.push(mod(-d.reduce((a,b)=>a+b,0)));
   let t=0;const used=new Uint8Array(L),F=Array.from({length:p},()=>[]),pairs=[];
   for(let i=0;i<p-1;i++){
    t=mod(t+d[i]);if(!t)continue;
    let u=-1,v=-1;
    for(let j=0;j<L;j++)if(!used[j]){
     const k=by[mod(x[j]+t)].find(k=>!used[k]);
     if(k!==undefined){u=j;v=k;break;}
    }
    if(v<0)throw Error('pair stock');used[u]=used[v]=1;
    const j=F[i].length,k=F[i+1].length;
    F[i].push(1n<<BigInt(u+b));F[i+1].push(1n<<BigInt(v+b));pairs.push([i,j,k]);
   }
   F[0].push(1n,1n);let w=0;for(let j=0;j<b;j++){while(F[w].length===7)w++;F[w].push(1n<<BigInt(j));}let next=0;
   for(const f of F)while(f.length<7){while(used[next])next++;if(next>=L)throw Error('fill');f.push(1n<<BigInt(b+next++));}
   const sums=()=>F.map(f=>f.reduce((a,x)=>a+x,0n));
   const A=sums();
   if(A.reduce((a,v)=>a+v,0n)!==1n+(1n<<BigInt(7*p-2)))throw Error('height');
   for(const [i,j,k] of pairs)[F[i][j],F[i+1][k]]=[F[i+1][k],F[i][j]];
   if(sums().some((v,i)=>mod(Number((v-A[i])%BigInt(M)))!==d[i]||(v-A[i])%(1n<<BigInt(b))!==0n))throw Error('certificate');
   checks++;
  }
 }
}
return checks;
}
if(replay()!==336)throw Error('replay count');
```
