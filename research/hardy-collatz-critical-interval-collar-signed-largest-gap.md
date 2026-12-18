# At the critical interval width, only one signed Collatz rail fits

For each fixed r≥1, consider r successive accelerated odd steps on one of the signed rails T_s(x)=(3x+s)/2^v₂(3x+s), s=±1. Measure the multiplicative width of its r+1 visited odd sites by max/min. Define β=log₂3, and let G_r be the largest circular gap in `{0,{β},…,{rβ}}`. The sharp **asymptotic** width threshold is

    R_r = 2^(1−G_r).

Below it neither rail gives such paths with arbitrarily large starts; above it both do. **At the threshold, exactly one rail permits arbitrarily high paths of width strictly below R_r.** It is the plus rail if the largest gap's right endpoint occurs *later* in the time order than its left endpoint, and the minus rail otherwise. All largest-gap ties give the same answer. The nonadmitting rail has width strictly above R_r for all sufficiently large starts. This is about finite orbit segments, not cycles or total descent.

| steps r | critical width | rail that fits at equality of the bound |
|---|---:|:---|
| 1 | 4/3 | plus |
| 2–3 | 3/2 | minus |
| 4–5 | 27/16 | minus |
| 6–10 | 16/9 | plus |
| 11–15 | 4096/2187 | plus |
| 16–27 | 243/128 | minus |
| 28–38 | 129140163/67108864 | minus |

## Ideal width, then the signed affine correction

This reverses the question asked in the [marked-band phase compiler](https://github.com/eliottcassidy2000/math/blob/07ee0f9dd0d2168a3dcc6de84f00ad740ada97e8/research/collatz-marked-multiband-mechanical-halving-compiler.md): instead of fixing the bands and selecting a shared phase, ask how narrow one multiplicative interval can hold a segment.

Fix a halving word with cumulative total H_i. The i-th site is an affine function (Q_i x+s C_i), with Q_i=3^i/2^H_i and C₀=0. Its limiting log height relative to the start is iβ−H_i. All their fractional parts are fixed. Lifting these phases to a real interval of shortest width is equivalent to cutting at a largest circular gap, which leaves an arc of length 1−G_r. Since time zero has log height zero, choose the common integer translate accordingly. Any such lift has adjacent log differences in (−1,1), hence its halving exponents H_(i+1)−H_i are either one or two. They form a genuine word: prescribing positive halving exponents fixes an odd residue class modulo 2^(H_r+1), which has representatives arbitrarily large (and initially prime to 3 if desired). Thus every ideal minimizing cut is arithmetically available.

Within a fixed word the Q_i are distinct by multiplicative independence. For sufficiently large x, the minimum and maximum sites occur at the unique indices with smallest and largest Q_i, say L and U. The signed affine contribution is ordered in time, because

    C_i/Q_i = Σ_(j<i) 2^H_j / 3^(j+1)

strictly increases with i. Consequently the ratio of these two actual sites is on the side of Q_U/Q_L given by the sign of s(C_U/Q_U−C_L/Q_L). In the minimizing cut the skipped circular gap goes from U to L. If L>U the plus sign decreases the ratio, and otherwise the minus sign does. If two gaps tie, equality of their ratios on the circle implies 3^(L−U)=2^integer times 3^(L′−U′), hence L−U=L′−U′. So the permitted sign does not depend on arbitrarily breaking a tie. Any non-minimizing word eventually misses the threshold: for width at most R_r<2 and sufficiently large sites every step has halving exponent in {1,2}, leaving a finite catalogue of words.

For example the plus a=2 step has ratio 4x/(3x+1)<4/3. At r=2 the minus word (1,2) has starts 21, etc. in its residue class; 21→31→23 fits strictly below 3/2. The opposite signs fail at those critical widths at sufficiently large height. This is the same lesson as the [two-generation signed fork](https://github.com/eliottcassidy2000/math/blob/ce293ad708141e2b813b0df8f438a3e213bc594b/research/hardy-collatz-minus-two-generation-fork-unattained-sharp-collar.md), with a different mark: the limiting ratio is shared, but the time order of the affine carry decides which rail fits.

## Integer replay of the threshold table

```javascript
const cmp=(a,b)=>{const d=a[0]*b[1]-b[0]*a[1];return d<0n?-1:d>0n?1:0}
function g(a,b){return b===0n?a:g(b,a%b)}
let rows=[];
for(let r=1;r<=38;r++){
 const P=Array.from({length:r+1},(_,i)=>{const x=3n**BigInt(i);return {i,frac:[x,1n<<BigInt(x.toString(2).length-1)]}}).sort((a,b)=>cmp(a.frac,b.frac));
 let K=[1n,1n],step=0,all=0;
 for(let j=0;j<P.length;j++){
  const a=P[j],b=P[(j+1)%P.length],R=[b.frac[0]*a.frac[1]*(j===r?2n:1n),b.frac[1]*a.frac[0]];
  const z=cmp(R,K);if(z>0){K=R;step=b.i-a.i;all=1}else if(z===0){if(step!==b.i-a.i)throw Error('tie direction');all++}
 }
 const d=g(2n*K[1],K[0]);rows.push([r,(2n*K[1]/d)+"/"+(K[0]/d),step>0?"+":"−",step,all])
}
return rows.filter(([r],i)=>!i||rows[i][1]!==rows[i-1][1])
```
