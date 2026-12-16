# Odd overlaps give the sharp unsigned slack charge for the exponential fence

In the strict full-rank minimum-sign sector, for dyadic width P=2m+2≥8 a full gap is at least
     
    56·2^m − 10m² − 34m − 52.
     
This gives 6,388 at width 16 and 1,832,196 at width 32. The leading coefficient was 53 in the [even-overlap proof](https://github.com/eliottcassidy2000/math/blob/96bd80d738e41e51586fce3a26917879a01cb6df/research/gilbreath-minimum-sign-exponential-overlap-slack-fence.md). Moreover **56 is the exact leading coefficient of this unsigned row-2/row-4 relaxation**, not just the best among the two parity covers. This is not a sharpness claim for all the frozen signs or for actual prime gaps.

## The complementary charge

As in the [two-integration proof](https://github.com/eliottcassidy2000/math/blob/395d8ccc4ecaf7e26471f9626c485815569d59d1/research/gilbreath-minimum-sign-exponential-two-integration-gain.md), use half-gaps X, row floors B(2k)=3·2^k−2 and B(2k+1)=4·2^k−2, and S_j=X₂(j)−B(j)≥0. The first three forward comparisons are positive, so X₀ is obtained by two positive integrations and X₄(j)=|Δ²X₂(j)|. The full-gap slack contribution is twice Σ_j (2m−j)S_j for 0≤j≤2m−1.

At even j=2k the bare B second difference is 2^k. At odd j=2k+1 it is *zero*. The row-four bound and triangle inequality therefore yield
     
    S_(2k)   + 2S_(2k+1) + S_(2k+2) ≥ 2·2^k − 2,
    S_(2k+1) + 2S_(2k+2) + S_(2k+3) ≥ 4·2^k − 2,
     
for 0≤k≤m−2. Charge only the second family, with multiplier λ_k=m−1−k. The charge on each even center equals its integration weight, and on each shared odd flank the sum of consecutive multipliers equals its integration weight. The other sites are undercharged. Summing and doubling gives
     
    2 Σ_(k=0)^(m−2) (m−1−k)(4·2^k−2)
      = 8·2^m − 2m² − 6m − 8.
     
Add this to the previous 48·2^m−8m²−28m−44. Width eight still has the stronger 272 arithmetic-wheel lower bound.

## Exact obstruction to charging these inequalities again

Set S₀=0, take every odd-indexed S to be zero, and let S_(2k)=2^k−1 for 1≤k≤m−1. Every odd-centered inequality above is tight, and all the even-centered inequalities hold (at k≥1 their left side is 3·2^k−2). All the nonzero S sit at fully charged sites. Consequently the primal and dual costs agree exactly in the relaxation using nonnegativity and *all* the displayed inequalities. Optimizing still further over nonnegative combinations of the same inequalities cannot help.

This extremizer exposes the information lost in that relaxation. In it Δ²X₂(2k+1)=−B(2k+1) always. But in the full-rank minimum-sign stencil, invisible fourth-row gates carry no negative sign: by the [minimum-sign equality case](https://github.com/eliottcassidy2000/math/blob/6afdd3ebde70bd5fde1a9b2f3dc9e59223da0641/research/gilbreath-zero-mixed-rank-exact-sign-cost.md), a negative there would increase the budget without doing any required alternating cancellation. At width P≥16, j=5 is one such invisible gate (j&4≠0). The relaxed extremizer is thus not itself an admissible stencil. The next bound needs this signed information, higher rows, or a separate arithmetic constraint.

## Exact replay

```js
for(let m=2n;m<=128n;m++){
 const P=2n*m+2n, w=Array.from({length:Number(P-2n)},(_,j)=>2n*m-BigInt(j));
 const S=w.map((_,j)=>j%2?0n:(1n<<BigInt(j/2))-1n), charge=w.map(()=>0n);
 let sum=0n;
 for(let k=0n;k<=m-2n;k++){
  const j=Number(2n*k), A=1n<<k, c=m-1n-k;
  if(S[j]+2n*S[j+1]+S[j+2]<2n*A-2n||S[j+1]+2n*S[j+2]+S[j+3]!==4n*A-2n)throw Error("primal");
  charge[j+1]+=c; charge[j+2]+=2n*c; charge[j+3]+=c;
  sum+=2n*c*(4n*A-2n);
 }
 if(charge.some((a,j)=>a>w[j]||S[j]&&a!==w[j]))throw Error("dual");
 const analytic=8n*(1n<<m)-2n*m*m-6n*m-8n;
 if(sum!==analytic||sum!==2n*S.reduce((a,s,j)=>a+s*w[j],0n))throw Error("gap");
 const gap=56n*(1n<<m)-10n*m*m-34n*m-52n;
 if(m===7n&&gap!==6388n||m===15n&&gap!==1832196n)throw Error("width");
}
```

Three reusable mechanisms: [paired tournament contrasts](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/paired-tournament-walsh-vanishing-and-one-toothpick-repair.md) teach keeping the missing parity class; [overlapping interval syndrome reads](https://github.com/eliottcassidy2000/math/blob/c0a54c9143ab892ca6acc9dab6604249bfec17b5/research/gilbreath-two-color-handoff-sharp-interval-syndrome.md) distinguish support overlap from double-charging; [square-retaining tree duals](https://github.com/eliottcassidy2000/math/blob/cdcc409d924ed2042443d988892ffef0ced4ce71/session208/square-bounds/PROOF.md) motivate matching a weighted certificate to a primal witness rather than optimizing one side alone.
