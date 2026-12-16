# Three forced fourth-row signs improve the exponential gap fence

At dyadic width P=2m+2 and full rank, in the strict minimum-sign sector an actual realization of the stencil has largest full gap at least
     
    56·2^m − 10m² − 34m − 52
        + 8 Σ_(t=0)^(P/8−2) (m−4−4t)(2·2^(4t+3)−2).
     
This is **6,724** at width 16 and **1,945,908** at width 32. It uses the forced sign pattern, not just heights. No assertion is made for ties, for a partial rank, or about the existence of such prime-gap rows.

Start with the [optimal unsigned overlap charge](https://github.com/eliottcassidy2000/math/blob/d72b86c59e395a656e037d29af6982e6a3e5f87e/research/gilbreath-minimum-sign-optimal-unsigned-overlap-charge.md). For row-two slack S, the center at offset j+1 is charged positively in the unsigned inequality for |Δ²X₂(j)|. If j is a forced-positive row-four comparison, we can replace that inequality by the actual signed one:
     
    S_j − 2S_(j+1) + S_(j+2) ≥ B(j) − Δ²B(j).
     
The right side is identical to the unsigned one because Δ²B is nonnegative. A fourth-row comparison is invisible when j&4≠0. For the equality case of [the exact sign budget](https://github.com/eliottcassidy2000/math/blob/6afdd3ebde70bd5fde1a9b2f3dc9e59223da0641/research/gilbreath-zero-mixed-rank-exact-sign-cost.md), those comparisons must be positive: a negative at an invisible gate would be an extra sign, not part of the required pattern at visible gates.

For each j=8t+6 with both neighboring inequalities available, replace the odd charges at j−1 and j+1 by their signed versions with the *same* weights. This releases 4λ_(j−1) and 4λ_(j+1) units of capacity at slack sites j and j+2, respectively. The signed inequality at the intervening even j has coefficients +1,−2,+1 there and at the middle: add it with multiplier μ=4λ_(j+1)=4(m−4−4t). It fits the two released capacities, and *decreases* the middle site's charge. Different triples are disjoint. Thus the new weighted sum still never exceeds the two-integration weights at any site, and each added term buys 2·μ·(2·2^(4t+3)−2) in full-gap units.

The new increment divided by 2^m tends to Σ_(u≥0)(3+4u)/16^u = 784/225. The leading coefficient is therefore at least 56+784/225=13384/225 ≈59.48444. The proof does not optimize among all signed comparison information.

```js
for(let k=3n;k<=15n;k++){
 const P=1n<<k, m=P/2n-1n, w=Array.from({length:Number(P-2n)},(_,i)=>2n*m-BigInt(i)), a=w.map(()=>0n);
 const put=(j,c,s)=>{const i=Number(j);a[i]+=c;a[i+1]+=2n*s*c;a[i+2]+=c};
 for(let j=1n;j<=P-5n;j+=2n)put(j,(P-3n-j)/2n,j%8n>=5n?-1n:1n);
 let extra=0n;
 for(let t=0n;t<=P/8n-2n;t++){
  const j=8n*t+6n,c=4n*(m-4n-4n*t);
  put(j,c,-1n);extra+=2n*c*(2n*(1n<<(4n*t+3n))-2n);
 }
 if(a.some((v,i)=>v>w[i]))throw Error("double charge");
 const ans=56n*(1n<<m)-10n*m*m-34n*m-52n+extra;
 if(P===16n&&ans!==6724n||P===32n&&ans!==1945908n)throw Error("formula");
}
```
