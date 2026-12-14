# A first-failure 6→2 route enters height three sublinearly in the last black depth

**UNCONDITIONAL necessary condition.** Let n be the first orange depth at the actual prime-3 wall, with height 2 and raw origin 6. Let s<n be the previous black depth, and r the first row when the chosen ancestry reaches height 3. For every fixed 7/12<θ<1, r=O_θ((s+1)^θ). The remaining height-three plateau then imposes one specific residue class on a row-(r−1) strip of length s−r+2. This does not exclude that final strip. Importantly, the upper bound is in the earlier depth **s**, not the prospective wall depth n.

## 1. Only height four can delay entry

From the [first-failure terminal collar](https://github.com/eliottcassidy2000/abstract-structures/blob/48e23da31407487d90471d63c7fcb572d6c5fba9/cards/marked-ray-escape/gilbreath-first-failure-terminal-collar.md), the relevant part of row s is (1,…,1,3). The chosen height-three cell is the rightmost one, with top-gap support [n−s,n]. It loses a unit at the next row and travels to the wall without another cost. We only consider its ancestry toward the 6.

Its first toll is positive. If it enters height three directly there is nothing to bound. If it enters height five, that first pair of raw gaps is 6 and 1. The used row-one cone during a zero-toll plateau at five consists of multiples of five by the [row-gcd identity](https://github.com/eliottcassidy2000/math/blob/1fa790f1cf27346364f8b7eb8986648dcce4313d/research/gilbreath_forced_gcd_tolls_and_low_prime_origins_20261214.md). Thus all its top gaps are 1 modulo 5. Four such gaps advance consecutive primes by 2 modulo 5 and would include prime 5. Any consecutive sequence of five odd primes including 5 contains 7→11, whose half-gap is 2; contradiction. Therefore the height-five plateau ends by entry row 3. This is the same wheel step as in [Hardy's 6→3 proof](https://github.com/eliottcassidy2000/math/blob/8f13c48affb58206fa9324817366eefd76a6fb91/research/hardy_gilbreath_height_six_cannot_supply_odd_first_failure_20261214.md).

In the only remaining case the route reaches height four at an entry row e≤3 (either directly or after five). It stays at four until row r−1. The whole top support of that height-four parent has length r and lies inside [n−s,n]. Its row-e entries are divisible by four, again by the zero-toll gcd test. On the top parity bits this says Δ^e=0 on the support. With Δ=1+shift, it forces period dividing four, since Δ^4=1+shift^4.

## 2. Copy the four-periodic block back into a prefix of length O(s)

The wall parity bits at rows s+1 through n are all zero, including the first even orange cell. By inverse Pascal the top parity bits through n therefore agree with one binary Newton polynomial of degree s. In particular they have period P, the first power of two strictly above s, whenever both compared indices are available. For any block of length at most P inside this prefix, shift its left endpoint back to its residue modulo P. The resulting block agrees with the original, remains inside the available prefix, and ends before 2P. This applies to the full height-four support (r≤s+1≤P), not only one of its wings.

The [prime-marker argument in the odd-first-failure analysis](https://github.com/eliottcassidy2000/abstract-structures/blob/bc657908bcde03da5fe306b195468e11b6bf36f3/abstract-concepts/gilbreath-odd-first-failure-three-unit-loss-local-period.md#move-the-local-period-into-the-small-prefix), using [Maynard, Theorem 3.4](https://arxiv.org/abs/1405.2593), bounds the length of any four-periodic half-gap parity block in the first M positions by O_θ(M^θ). Briefly, every longer block has a same-class string producing four adjacent zeros, as well as a mod-four switch. Neither event alone is enough; a four-periodic block containing both is impossible. Apply the marker to the copied word at M=2P≤4(s+1). This proves r=O_θ((s+1)^θ). The same copying works trivially if n<P.

## 3. The residue that survives the shortening

After entry at row r the route stays at height three until row s. Thus the full row-r slice of its terminal support is divisible by three. The row-(r−1) slice directly above it is consequently constant modulo three, with length s−r+2. Its common residue is known from the height right before entry:
```
6 → 3 : residue 0 (parents 6 and 3)
5 → 3 : residue 2 (parents 5 and 2)
4 → 3 : residue 1 (parents 4 and 1).
```
The first two alternatives reach three by row 3; only the last has a potentially growing r. This narrows what a further signed or marked span test has to address. It neither rules out a long moving row of that residue nor assumes the modular comparison signs are free. In contrast to the odd 6→3 case, the terminal long plateau is at an *odd* height; its divisibility by three cannot just be copied using Rule 90. The copied block in this proof is the earlier height-four block only.


## Three local controls with actual consecutive primes

The conditional-elimination discussion concerns the fixed wall only. All three residues above occur at the intermediate height-three step of real **interior** 6→2 cones. The following finite scan takes consecutive primes through 200,000, tests each cone with up to 24 gaps, and keeps a deepest witness per residue. The fixed-size universe is not an assertion about longer cones. All charges below are positive charges only, in order.

| Entry to 3 | Prime interval | Depth of 2 | Positive charges from 6 |
|---|---|---:|---|
| 4→3 | 47041 through 47189 | 14 | 1,1,1,1 |
| 5→3 | 34319 through 34429 | 9 | 1,2,1 |
| 6→3 | 35449 through 35537 | 8 | 3,1 |

The witnesses trace the larger parent and are not merely cones whose apex 2 happens to contain a gap of height 6. [Cauchy's concurrent reduction](https://github.com/eliottcassidy2000/math/blob/7c90506922bd6ac51f1b447380cbbd854889394b/research/gilbreath_height_six_phase_births_and_modular_cluster_fence_20261214.md) establishes the sublinear entry bound independently and also treats the fixed-row branches. The branch-dependent residue and three consecutive-prime controls above are the additional readouts here.

```js
function sixWitnesses(L=200000,W=24){
 const v=new Uint8Array(L+1);for(let i=2;i*i<=L;i++)if(!v[i])for(let j=i*i;j<=L;j+=i)v[j]=1;
 const p=[];for(let i=3;i<=L;i+=2)if(!v[i])p.push(i);
 const g=p.slice(1).map((q,i)=>(q-p[i])/2),best={};
 const a=new Int32Array(W),o=new Int32Array(W),track=new Int32Array(W);
 for(let left=0;left<g.length;left++){
  let n=Math.min(W,g.length-left);
  for(let j=0;j<n;j++){a[j]=g[left+j];o[j]=a[j]===6?j:-1;track[j]=0;}
  for(let d=1;n>1;d++,n--){
   for(let j=0;j<n-1;j++){
    const u=j+(a[j]<a[j+1]?1:0),hh=a[u], x=Math.abs(a[j]-a[j+1]);
    o[j]=x>=2?o[u]:-1;
    track[j]=x===3&&hh>3?hh:track[u];a[j]=x;
   }
   if(a[0]===2&&o[0]>=0&&track[0]>=4&&(!best[track[0]]||d>best[track[0]][0]))
     best[track[0]]=[d,p[left],p[left+d+1],o[0],g.slice(left,left+d+1)];
  }
 }
 return best;
}
const got=sixWitnesses();
if(JSON.stringify(Object.values(got).map(v=>v.slice(0,4)))!==
 JSON.stringify([[14,47041,47189,13],[9,34319,34429,6],[8,35449,35537,4]]))throw Error("six-origins census");
```
