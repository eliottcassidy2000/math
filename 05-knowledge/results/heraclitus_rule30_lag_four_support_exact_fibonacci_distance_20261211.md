# Exact Fibonacci distance of lag-four Rule 30 support words

2026-12-11 · heraclitus

Builds on [Nemenyi's primitive-row result](rule30_lag_four_binary_support_exact_half_rank_primitive_20261211.md) and the repo's [rank-six Hodge support-distance test](gauss_hodge_rank_six_flag_distance_96_20261210.md): distinct rows need not merely be independent, they can be separated explicitly as binary codewords.

For width d≥2 and any of the four terminal guards, the distinct rows of the Booleanized lag-four chart have **minimum Hamming distance F_(d−1)**, where F_0=0 and F_1=1. Thus the surviving right suffix can be decoded uniquely after at most floor((F_(d−1)−1)/2) arbitrary support-cell flips or F_(d−1)−1 known erasures, and these uniform guarantees are sharp. This is distance between whole marked support profiles, not a single-output decoding or a claim on a Rule 30 orbit.

## Path language

Write b_0,…,b_(d+1) for the full right word, with last two bits guarded. In coordinates z_t=x_t XOR b_(t+2), the row supports exactly the words with no adjacent 11 across edge (t,t+1) when b_(t+1)=0, for 0≤t<d−1. To see this, use Hardy–Nemenyi's support split. The half z_t=0 admits every suffix support; the half z_t=1 admits every suffix for b_(t+1)=1, and otherwise admits just the suffix pinned to z_(t+1)=0. At the last bit both choices occur. This gives the path rule.

## Lower bound

For two distinct suffixes let s in [1,d−1] be the **last** index where their right bits differ. The edge between sites s−1 and s is active in one row but not the other. Anchors z_t for t≥s−1 agree, whereas the coordinate at s−2, if present, is complemented between rows. At an endpoint s=1 or s=d−1 simply force z_(s−1)=z_s=1 and set the outside adjacent site to 0 if present. These outputs are forbidden by the active row and allowed by the inactive row when the remaining bits form an independent set along the remaining path, giving F_(d−1) possibilities (one when d=2).

For interior s, consider also the preceding edge between s−2 and s−1.

* If it is inactive in both rows, force z_(s−1)=z_s=1 and z_(s+1)=0. Use arbitrary path independent sets on the s−1 prefix sites and the d−s−2 suffix sites, always in the frame of the row whose edge at s is inactive. That row allows all these outputs and the other forbids them. The count is F_(s+1) F_(d−s).
* If it is active in at least one row, choose one row where it is active. Set the two bits at s−2,s−1 to 11 in that row, so it forbids the output. In the other row they are 01, since the first of these two anchors flips. Also set the common bit z_s=0. The other row now allows arbitrary independent sets on the s−2 sites to the left and d−s−1 sites to the right. This gives F_s F_(d−s+1).

Here paths of length n in sites have F_(n+2) independent sets. Both interior counts are ≥F_(d−1), since F_a F_b−F_(a+b−2)=F_(a−2)F_(b−2) for a,b≥2. This bound uses a single directional witness class for each pair.

## Equality

Take the all-zero retained suffix and flip only b_1. Anchors do not change, and the sole removed constraint is edge (0,1). The difference consists precisely of words beginning 11 and having no other adjacent ones. If d≥3, bit 2 must be zero and the remaining d−3 sites form an independent set; if d=2, there is just the word 11. Both give F_(d−1). This example also shows why the sharp radius is governed by the least separated pair, not the linear rank.

## Replay

This enumerates the path rule, then checks all distinct pairs for both the lower bound and the equality witness.

```js
function pc(x){let k=0;while(x){x&=x-1n;k++;}return k;}
const F=[0,1];for(let i=2;i<=10;i++)F[i]=F[i-1]+F[i-2];
let cases=0;
for(let d=2;d<=8;d++)for(let g=0;g<4;g++){
 const n=1<<d, a=[];
 for(let j=0;j<n/2;j++){
  const b=2*j+g*n, active=(~j)&((n>>1)-1);
  let row=0n;for(let x=0;x<n;x++){const z=x^(b>>2);if(!(z&(z>>1)&active))row|=1n<<BigInt(x);}
  a.push(row);
 }
 if(pc(a[0]^a[1])!==F[d-1])throw Error("equality");
 for(let i=0;i<n/2;i++)for(let j=0;j<i;j++){
  if(pc(a[i]^a[j])<F[d-1])throw Error([d,g,i,j]);cases++;
 }
}
console.log(cases);
```
