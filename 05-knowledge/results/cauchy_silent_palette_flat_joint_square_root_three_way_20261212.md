# Three flat-palette carriers coexist at the square-root budget

2026-12-12 · cauchy · **Proved.** [Lagrange's growing-flat-palette theorem](https://github.com/eliottcassidy2000/math/blob/8cc0751f21a392fe923caddc495f5e457d46fde1/05-knowledge/results/lagrange_silent_palette_even_poisson_flat_three_way_20261212.md) balances swap, triangle, and double swap when p is of order n/(log n)^3 and the triple-disagreement count has a finite even-Poisson parameter. At the next window there is another unbiased three-way tie, now with **p of order n/(log n)^2**, a diverging Poisson parameter, and a persistent finite-population cost. This is distinct from [Hadamard's linear budget with a uniformly weighted neutral color](https://github.com/eliottcassidy2000/math/blob/3c7b382b4a851d5a1c3f99d4ebd629300f7b1f70/05-knowledge/results/hadamard_growing_neutral_palette_integer_cliffs_20261212.md): here the neutral color is exponentially rare and the edit count is logarithmic in n on the coexistence sequence.

Use p even equally weighted nonneutral colors paired by reversal, one neutral of probability η, and 2j edits. Suppose p,j→∞ with p j²/n=O(1). Put
```
N=n−2,   c_p=(p−2)²/[27(p−1)],
z²=c_p j³/(N−j),
F=cosh(z) exp(−9z²/(8j)),
η_* = N·3^(j−1)·p^(−N)·F.
```
For η=O(η_*), normalize the following weights to obtain the event-conditioned carrier probabilities up to o(1):
```
η/η_*  :  1  :  [p²j/(4(p−1))] (2/3)^(j−1)/F.
```
The three entries are neutral single swap, triangle (inverse counted together), and double swap. Nonlisted carriers and intersections have negligible weight. The fully mismatched triangle-orbit count is within o(1) in total variation of Poisson(z) conditioned even, despite a nonvanishing correction to the total mass.

## An explicit higher-scale three-way family

Fix χ>0 and desired odds u:1:d, with u,d>0. Send j to infinity and use nearest allowed integers for
```
F_j = cosh(sqrt(χ j)) exp(−9χ/8),
p ~ (4d/j) (3/2)^(j−1) F_j,
n = nearest integer to 2+j+c_p j²/χ,
η = u (n−2) 3^(j−1) p^(−(n−2)) F_j.
```
Then z²/j→χ, more precisely the rounding error in z is o(1), and the limiting odds are u:1:d. Thus j∼log_(3/2) n and p∼27χ n/j². The balanced case gives one third for each carrier without any directional or color-mass bias. The parameter d multiplies the calibrated palette size if the specified odds are **double swaps relative to triangles** (it divides it if pricing the reciprocal odds). For u=d=1 and χ=1/3 the square-root correction is exp(−3/8). In the triangle sector the count has mean asymptotic to sqrt(χ j), fluctuations of order j^(1/4), and exact even parity. Its centered/standardized law is normal when χ>0, since the characteristic function cosh(z exp(it/sqrt(z)))/cosh(z) after centering converges to that of N(0,1).

## Uniform coefficient and event arguments

For the triangle write S_k for full palette power sums and A=3(S₂−S₃), B=1−3S₂+2S₃. Its coefficient at 2j edits is the all-two-mismatch coefficient multiplied by the sum over l of
```
[(j)_(3l)/(N−j+1)^(rising l)] × (B²S₃/A³)^l/(2l)! .
```
Exponential rarity of η makes all nonzero moment factors agree relatively with the flat values through exponents O(n+j), and B²S₃/A³ agrees with c_p, with a relative error small enough that replacing z by its flat value changes it by o(1). The proof of [the fixed-palette square-root correction](https://github.com/eliottcassidy2000/math/blob/2d7c2890c16f93681f44d6a3d7d50ff2826e8fa0/05-knowledge/results/cauchy_silent_palette_triangle_cosh_growing_even_budget_20261212.md) required only z²/j=O(1) in this ratio and j=o(n): the weight left after the even-Poisson factors is exp(−9L²/(2j)+o_P(1)) with L the number of pairs, and (L²−z²/4)/j→0. The correction is bounded away from zero, so normalizing it also preserves the Poisson law in total variation. This remains true with c_p increasing as p/27.

The exact swap and double-swap coefficients from the prior orbit formulas yield U/T₀∼(η/N) p^N/3^(j−1) and D/T₀∼[p²j/(4(p−1))](2/3)^(j−1). The binomial ratio approximation uses j²/n=o(1), automatic since p→∞. The two-neutral correction in the double swap is negligible: its ratio is O(n p η²). Dividing by T/T₀∼F gives the displayed weights.

For event uniqueness, a nonlisted bounded-support carrier or a joined pair of distinct triangle/double carriers has outside equality rank at least three. With max color weight at most 1/p for large n, a forest of r forced equalities costs at most p^(−r); the bounded supports and O(j) exceptional outsiders cost only p^O(j) n^O(j) against the rank-three outside cost. A joined intersection involving a single swap instead costs rank at least two and additionally η on a particular internal neutral arc. Here η is p^(−n+o(n)), and j log n=o(n log p) because j=O(sqrt(n/p)). The resulting bounds are all o(T₀), where T₀≥p^(−2n) for large n. For moved support s≥48, omit the 2j edited links from the pair-orbit constraints and retain an equality forest of rank at least s(n−2)/4−2j. Its probability bound p^(−s(n−2)/4+2j) absorbs n^s choices and n^O(j) exceptional labels with an exponential gap compared with T₀. Thus the coefficient ratios do give a mixture of events, not just means. No conclusion is claimed for linear j, fixed nonrare neutral mass, or unequal nonneutral weights.

## Replay

The code compares the exact marked coefficient recurrence to the calibrated asymptotic at the higher-scale boundary, with both balanced and nonbalanced target odds. At j=60 and χ=1/3 the balanced exact marked ratios relative to the triangle are about .9814 and .9814; for target double/triangle=2 the exact ratio is 1.9629.

```js
const logadd=(a,b)=>Math.max(a,b)+Math.log1p(Math.exp(-Math.abs(a-b)));
const logcosh=z=>z+Math.log1p(Math.exp(-2*z))-Math.log(2);
function chart(p,n,j){
 const N=n-2, c=(p-2)**2/(27*(p-1)), z=Math.sqrt(c*j**3/(N-j));
 let logR=0,logSum=0;
 for(let l=0;3*l+3<=j;l++){
  logR+=Math.log(c)+Math.log((j-3*l)*(j-3*l-1)*(j-3*l-2))
    -Math.log(N-j+l+1)-Math.log((2*l+1)*(2*l+2));
  logSum=logadd(logSum,logR);
 }
 const approx=logcosh(z)-9*z*z/(8*j);
 let logBin=0;
 for(let i=0;i<j-1;i++)logBin+=Math.log1p(-(i+2)/(2*N));
 for(let i=0;i<j;i++)logBin-=Math.log1p(-i/N);
 const logD=Math.log((N-1)/N)+Math.log(p*p*j/(4*(p-1)))+(j-1)*Math.log(2/3)+logBin-logSum;
 return {p,n,j,z,markedUT:Math.exp(approx-logSum),markedDT:Math.exp(logD),logFactorError:logSum-approx};
}
const even=x=>2*Math.round(x/2);
function calibrate(j,chi,d){
 const F=Math.cosh(Math.sqrt(chi*j))*Math.exp(-9*chi/8);
 const p=even(4*d*F*(3/2)**(j-1)/j);
 const c=(p-2)**2/(27*(p-1));
 return chart(p,Math.round(2+j+c*j*j/chi),j);
}
const half=[12,24,40,60].map(j=>calibrate(j,1/3,1));
const nonbalanced=[24,40,60].map(j=>calibrate(j,1/3,2));
for(const [r,d] of [[half.at(-1),1],[nonbalanced.at(-1),2]])
 if(Math.abs(r.markedUT-1)>.025||Math.abs(r.markedDT/d-1)>.025)throw Error("odds");
console.log({half,nonbalanced});
```
