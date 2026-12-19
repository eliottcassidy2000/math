# Optimal finite-prefix discrimination of the Rule 90 and Rule 150 report clocks

The [address-ratio extremes](https://github.com/eliottcassidy2000/math/blob/c62d240eefb60130d387478723eb272298200b43/research/littlewood-rule150-rule90-sharp-address-likelihood.md) grow exponentially, but those exceptional addresses say little about an ordinary sample. Given n bits of one address drawn with equal prior from the Rule 150 last-born report measure or the Rule 90 singleton population measure, the best classification error e_n satisfies

    lim −log₂(e_n)/n = 0.0020422970… .

Here the exact answer is log₂(max_{0≤θ≤1} s(θ)), where s(θ) is the unique positive solution of

    Σ_(k≥0) p_k^θ r_k^(1−θ) s^(k+1) = 1,
    p_k = [4·2^k−(−1)^k]/[3(1+√5)^(k+1)],
    r_k = 2^k/3^(k+1).

The numerical maximizing θ is about 0.505962, with s≈1.001416615. This is a likelihood comparison of two public pooled time measures, not prediction of an automaton column.

## A tilted renewal gives both directions

Let P_n and R_n denote the two cylinder masses. Each complete run 1^k0 contributes p_k or r_k. The last run of j ones contributes the appropriate tail. For 0≤θ≤1 define independent tilted run weights a_k=p_k^θ r_k^(1−θ) s^(k+1), and let A_n be the cylinder measure built from them. All three run laws have geometric tails, each bounded above and below by positive constants times a fixed geometric power, since p_k is between positive constant multiples of (2/λ)^k and r_k is exactly geometric. The root is inside the geometric radius of convergence by monotone divergence at that radius. Comparing only the unfinished run gives uniform constants such that

    P_n(w)^θ R_n(w)^(1−θ) ≍ s^(-n) A_n(w)

for every word w and every n. The complete run factors cancel exactly. Since min(P_n,R_n)≤P_n^θ R_n^(1−θ), summing proves the exponential upper bound on error.

The maximizing θ is interior: both endpoints have s=1, while strict Hölder inequality at s=1 gives a sum below one for every interior θ, since p≠r. At an interior maximizer the implicit derivative gives Σ a_k log(p_k/r_k)=0. Under the tilted renewal law the log cylinder ratio therefore has drift zero by the strong law (divide the accumulated independent run rewards by the accumulated lengths). The unfinished run contributes o(n) almost surely: its length is O(log n) by a geometric-tail union bound, and the log ratio of its two tail masses is O(length+1). Thus for every ε>0 the cylinders with |log(P_n/R_n)|≤ε n have tilted mass tending to one. On them min(P_n,R_n) is at least exp(−ε n) P_n^θ R_n^(1−θ). Summing over those cylinders using the uniform comparison proves the matching error exponent as ε→0. The maximizer is unique: implicit differentiation twice gives (log s)''=−Σ a_k[log(p_k/r_k)+(k+1)(log s)']²/Σ a_k(k+1)<0, since the block log ratio is not linear in its length.

The numerical result is a root evaluation, not a rate-of-convergence claim for finite n.

```js
const L=1+Math.sqrt(5), f=k=>(4-(-.5)**k)/3;
function root(t){
 let a=.95,b=1.2;
 for(let j=0;j<55;j++){
   const s=(a+b)/2; let y=0;
   for(let k=0;k<160;k++)y+=f(k)**t*((s*2/3)*(3/L)**t)**(k+1)/2;
   if(y>1)b=s;else a=s;
 }
 return (a+b)/2;
}
let a=0,b=1;
for(let i=0;i<75;i++){
 const x=(2*a+b)/3,y=(a+2*b)/3;
 if(root(x)<root(y))a=x;else b=y;
}
const t=(a+b)/2;
console.log({t,s:root(t),bits:Math.log2(root(t)),hellinger:root(.5)});
```
