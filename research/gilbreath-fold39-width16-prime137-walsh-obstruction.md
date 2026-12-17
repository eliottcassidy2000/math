# Prime 137: a two-bit obstruction at width 16, invisible to individual bits

The [twelve-cell prime-127 cancellation](https://github.com/eliottcassidy2000/math/blob/7a48dcfe9d32dc1510d2a4e69916f5ec5fb0436e/research/gilbreath-twelve-cell-parity-all-words-prime127-cancellation.md) preserves the full word law. At width 16 there is an opposite case. Work on the 7# wheel, fold 39, with prime 137 and up to six other distinct primes q≥149. In the absence of a special collision use the one-hit model, with actual weights 1/(q−1). Every width ≤15 still agrees with that model. At width 16, every individual bit still has the same marginal, but the Walsh expectation of `(−1)^(bit₀+bit₁₅)` differs, when all six ordinary primes are present, by exactly

    1,096,531,200 / (48 · 136 · ∏(q−1)).

This is an exact periodic-wheel statement, not a theorem about consecutive actual primes.

## Why the exception takes two bits

Write W for the 48 increasing residues coprime to 210, and let phase s have anchor W[s]. Let site(s,j) be the actual positive displacement after j wheel sites (allowing wraps). The parity rule at fold 39 uses survivor ranks i,i+8,i+32,i+40 for bit i, in half-coordinates. For 16 bits the last rank is 55. Check candidate sites through 63: the maximum displacement is <298 and <4·137, so primes ≥149 cannot hit two sites, and 137 cannot hit three. A collision at distinct sites requires an even multiple of the prime because both sites are odd.

The live pairs have later slot v≤62 for a pair of positive sites and v≤61 for an anchor alias. For example a positive slot numbered 63 cannot affect rank 55 after at most seven other deletions. Scanning the 48 phases leaves only (s,u,v)=(16,1,62) and (17,0,61). The first term is the positive-pair difference (E_u−I)(E_v−I), the second the anchor correction I−E_v, where E deletes a marked site. These formulas follow by subtracting the fictitious one-hit law from the actual repeated residue class. Both multiply the same special prime weight. The nonzero terms need all six ordinary hits at distinct earlier sites, disjoint from u. Width 15 shifts the live cutoff back one, making both terms vanish.

For phase 16, after deleting u and the six ordinary sites, toggling v changes the last surviving site from 62 to 63 and flips only bit 15 (their full gap is 2). Reanchor at old site 1 to identify this ordinary mask with phase 17; the positive survivors are identical, but the first tap lies at the new anchor instead. Full anchor displacement 2 flips bit 0 alone in the baseline word. The two signs of the correction are opposite, so every individual marginal cancels: bit 0 never responds to the last-site toggle, and the change to bit 15 agrees across the phases. But their product responds to both flips. If χ is the baseline Walsh sign in phase 16, the net change is −4χ.

## Computation of the coefficient without enumerating the masks

The other eight-tap sites are read at ranks 0,8,32,40 and 15,23,47,55. Rank 0 has half-coordinate zero; rank 55 lands at site 62 with even half-coordinate. Six ordinary deletions are placed among slots 2..61. Sweep these slots: if j deletions have occurred before slot i, retaining i gives rank i−1−j (site 1 already deleted). Its sign is negative precisely for a tapped rank with odd half-coordinate. Deleting i increments j and has weight one. This gives the terminal signed totals for j=0..6:
`[1,12,−198,−4052,14647,114424,−380740]`.
In particular the net summed Walsh correction is −4(−380740)=1522960. Each deletion set actually has 6! assignments to the six named primes. Therefore **the coefficient in the named-prime expectation is 6! times this signed mask coefficient**:
`1,096,531,200 / (48 · 136 · ∏(q−1))`.
The coefficient 1522960 is the unordered-mask coefficient; for an elementary-symmetric expansion in ordinary prime weights the factor 6! appears as well.

```js
const gcd=(x,y)=>y?gcd(y,x%y):x;
const W=Array.from({length:210},(_,i)=>i).filter(i=>gcd(i,210)===1);
const s=(p,j)=>W[(p+j)%48]+210*Math.floor((p+j)/48)-W[p];
const live=[];
for(let p=0;p<48;p++) for(let u=0;u<=62;u++)
 for(let v=u+1;v<=62-(u===0);v++)
  if((s(p,v)-s(p,u))%137===0) live.push([p,u,v]);
if(String(live)!=="16,1,62,17,0,61") throw Error("live");
if(Math.max(...W.map((_,p)=>s(p,63)))>=298 || s(16,1)!==2 ||
   s(16,63)-s(16,62)!==2) throw Error("geometry");
const tapped=new Set([8,32,40,15,23,47,55]);
let f=[1,0,0,0,0,0,0];
for(let i=2;i<=61;i++){
 let a=Array(7).fill(0);
 for(let j=0;j<=6;j++){
   a[j]+=f[j]*(tapped.has(i-1-j)&&(s(16,i)/2)%2?-1:1);
   if(j<6)a[j+1]+=f[j];
 }
 f=a;
}
if(f[6]!==-380740 || (s(16,62)/2)%2) throw Error("Walsh");
```

In the tournament dictionary the two bits form the four input states of an XOR square: the one-bit observations cannot detect the correction, but the product character distinguishes its diagonals. Here the common deletion mask is what couples the two reads.
