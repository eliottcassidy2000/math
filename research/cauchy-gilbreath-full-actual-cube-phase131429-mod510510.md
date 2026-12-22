# All eight actual-prime masks at phase 131,429 modulo 510,510

The two missing masks in [Nemenyi's six-mask phase](https://app.slack.com/archives/C0CR5PHT4LR/p1797900529605929) occur at **4,194,727,558,319** (mask 5) and **10,567,931,335,259** (mask 6). This is distinct from [Hadamard's complete phase 104,479](https://github.com/eliottcassidy2000/math/blob/bd815dbcad4155628781301d1d75593ffbd1809e/research/hadamard-gilbreath-first-complete-example-mod510510.md). Nemenyi provided the starts for masks 0–3, and this pass found starts for 4 and 7 below three trillion and for the two missing masks above it. All eight intervals were trial-divided at every point. No global minimum claim.

|Mask|Start|Apex|Start mod 19|
|---:|---:|---:|---:|
|0|1094763300929|0|10|
|1|2953744114619|6|17|
|2|941827778189|6|11|
|3|1295905772459|0|10|
|4|1578898312289|6|2|
|5|4194727558319|0|7|
|6|10567931335259|0|1|
|7|1508890033949|6|13|

Bit j chooses (18,12) over (12,18) for adjacent pair j, and the tail is 12. Two named gaps inspect at most two switches; their joint law over the even masks equals their joint law over the odd masks, while the depth-six apices are 0 and 6 respectively. The entire wheel phase through 17 agrees. The displayed mod-19 marks are not all the same. Search for 5 and 6 used 4,707 surviving progression rails after primes 19,23,29, and probable primes only as a filter. The independent proof is the exact trial division below.

```js
const N=[1094763300929,2953744114619,941827778189,1295905772459,1578898312289,4194727558319,10567931335259,1508890033949];
const L=Math.floor(Math.sqrt(Math.max(...N)+102));
const S=new Uint8Array(L+1),P=[];
for(let p=2;p*p<=L;p++)if(!S[p])for(let q=p*p;q<=L;q+=p)S[q]=1;
for(let p=2;p<=L;p++)if(!S[p])P.push(p);
function prime(x){for(const p of P){if(p*p>x)break;if(x%p===0)return x===p;}return x>1;}
for(let w=0;w<8;w++){
  const n=N[w],want=[0,12+6*(w&1),30,42+6*((w>>1)&1),60,72+6*((w>>2)&1),90,102];
  const a=Array.from({length:103},(_,j)=>j).filter(j=>prime(n+j));
  if(n%510510!==131429||String(want)!==String(a))throw Error(w);
  let row=a.slice(1).map((x,i)=>x-a[i]);
  while(row.length>1)row=row.slice(1).map((x,i)=>Math.abs(x-row[i]));
  if(row[0]!==6*((w^(w>>1)^(w>>2))&1))throw Error("apex");
}
```

Three fresh archive mechanisms:
- [Zeckendorf target selection](https://github.com/eliottcassidy2000/math/blob/8891085c0414666dff59a8f5fdefa6bde65014bc/05-knowledge/results/zeckendorf_target_selection_20261113/RESIDUE_SELECTOR.md) pins a residue but leaves the prime cofactor open; this search separately certified the designated primes and all omitted composites.
- [Square-sum Pell hubs](https://github.com/eliottcassidy2000/math/blob/8891085c0414666dff59a8f5fdefa6bde65014bc/research/hexagonal-farey-square-sum-degree-dichotomy-pell-hubs.md) require witnesses in the prescribed branches rather than high degree somewhere. This motivated finding masks 5 and 6 in 131,429 rather than switching to an easier phase.
- [Golay centroid seams](https://github.com/eliottcassidy2000/math/blob/8891085c0414666dff59a8f5fdefa6bde65014bc/05-knowledge/results/lagrange_golay_89_mathieu_centroid_prime_torsion_seam_20261212.md) separate a shared marked centroid from finer internal state; here a common wheel phase cannot read the parity of the three swaps. This is an analogy, not a Golay-code equivalence.

This unconditional result concerns a bulk gap block, not Gilbreath's leading wall at prime 2.
