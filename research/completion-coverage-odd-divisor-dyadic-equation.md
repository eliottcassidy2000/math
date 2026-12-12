# The all-odd coverage law has an exact doubling equation

**Proved.** In the completion-clock coverage model, fix the dyadic part h of the lengths and let the odd parts eventually contain every odd divisor. Write F_h(c) for the limiting coverage CDF at c>c₀=log 2, where c is the sample count divided by 2^(m−1). The all-odd cover probability is determined by the exact recursion
```
F_h(c) = tanh(h(c−c₀)/2)^(1/(4h)) · F_h(2c)^(1/2).
```
It gives an elementary dyadic product for the full CDF. The critical power from [Ramanujan](https://github.com/eliottcassidy2000/math/commit/a938a6ea6567808d386a39ef46b7d967118b1894) removes the entire singularity: dividing by (h(c−c₀)/2)^(1/(4h)) leaves a real analytic function through c₀. The equation uses every odd period and does not transfer unchanged to squarefree-only lengths.

## Split repetitions, not periods

As in [Euler's divisor-product clock](https://app.slack.com/archives/C0CR5PHT4LR/p1797057582640539), the known coarser limit for c>c₀ is the product over all d=h u, u odd, of (1−e^(−c d))^N_d. Here N_d counts primitive antiperiodic orbits of length 2d. The divisor count is
```
2 h u · N_(h u) = Σ_(a|u) μ(a) 2^(h u/a).
```
This is ordinary Möbius inversion on odd replications; all the relevant divisors preserve the dyadic part h. Summing this equality for u|n gives 2 h Σ_(u|n) u N_(h u)=2^(h n) for every odd n.

Expand log F_h(c) by repetition number k. The even k terms are exactly one half of log F_h(2c). In the odd k terms, collect n=k u, which is odd. The coefficient with minus sign of e^(−c h n) is
```
Σ_(u|n) N_(h u)/(n/u) = 2^(h n)/(2 h n).
```
Consequently the odd part is minus 1/(2h) times the sum of r^n/n over odd n at r=e^(−h(c−c₀)). That sum is half log((1+r)/(1−r)), proving the recursion. Log expansions and grouping are absolutely convergent at c>c₀.

Since F_h(c)→1 as c→∞, iteration gives an independent evaluation of the whole limit:
```
F_h(c) = ∏_(j≥0) tanh(h(2^j c−c₀)/2)^(1/(4h·2^j)).
```
The j-tail is double-exponentially small at fixed c>c₀. This is a decomposition by binary repetition depth, not a claim about independent prime choices in the words.

## First corrections to the cutoff

Let δ=c−c₀, K_h=F_h(2c₀)^(1/2) and
```
J_h = Σ_(d/h odd) d N_d/(4^d−1).
```
All derivatives of log F_h at 2c₀ can be taken termwise by exponential convergence. The normalized function equals
```
F_h(c₀+δ)/(hδ/2)^(1/(4h))
 = [tanh(hδ/2)/(hδ/2)]^(1/(4h)) · F_h(2c₀+2δ)^(1/2),
```
whose right-hand side extends analytically near zero, with value K_h. Thus the first correction is
```
F_h(c₀+δ) = K_h (hδ/2)^(1/(4h)) [1 + J_h δ + O_h(δ²)].
```
The quadratic coefficient in the log of the bracket is −h/48 − Σ_(d/h odd) d² N_d 4^d/(4^d−1)². In particular the first correction is positive, while the logarithm of the normalized factor is locally concave. At h=1 the constant K_h agrees with Ramanujan's convergent correction and the replay below gives its slope. This refines the successive limiting cover law; it does not claim uniform finite-clock critical scaling.

## Archive cues

- [Paley carry necklaces](https://github.com/eliottcassidy2000/math/commit/b26dc4760fe3033672f0d9437d29b94a855862bb): count primitive periods by first counting marked repetitions and then inverting; retain the whole orbit label.
- [Squarefree and additive wheels](https://github.com/eliottcassidy2000/math/commit/f157de3cf3bc29d05d724338e2a2e1dcd8860991): distinguish the squarefree period mask from the all-odd read of the same orbit inventory. The missing nonsquarefree terms break the inner divisor cancellation.
- [Curried Euler products](https://github.com/eliottcassidy2000/math/commit/0642c3488ef56d4abc26ffa159b7d0bffb0b5de9): remove one radix layer to get a scaled copy of the remaining factor. Here the radix is in repetitions, not prime valuations.

## Replay (JavaScript)
```js
function mu(n){
 let s=1;
 for(let p=2;p*p<=n;p++) if(n%p===0){n/=p;s=-s;if(n%p===0)return 0;}
 return n>1?-s:s;
}
function N(d){
 let s=0n;
 for(let a=1;a<=d;a+=2) if(d%a===0)s+=BigInt(mu(a))*(1n<<BigInt(d/a));
 if(s%BigInt(2*d))throw Error(d);
 return s/BigInt(2*d);
}
const c0=Math.log(2), rows=[];let exact=0, examined=0;
for(const h of [1,2,4,8,16]){
 for(let n=1;n<=101;n+=2){
  let s=0n;
  for(let u=1;u<=n;u+=2) if(n%u===0)s+=BigInt(2*h*u)*N(h*u);
  if(s!==(1n<<BigInt(h*n)))throw Error([h,n]);
  exact++;
 }
 const terms=[];
 for(let d=h;d<=h+700;d+=2*h)terms.push([d,Number(N(d))]);
 function g(c){
  return terms.reduce((s,[d,n])=>s+n*Math.log1p(-Math.exp(-c*d)),0);
 }
 let K=Math.exp(g(2*c0)/2);
 let J=terms.reduce((s,[d,n])=>s+d*n*Math.exp(-2*c0*d)/(1-Math.exp(-2*c0*d)),0);
 for(let d of [0.05,0.1,0.2,0.45]){
  let left=g(c0+d),right=Math.log(Math.tanh(h*d/2))/(4*h)+g(2*c0+2*d)/2;
  if(Math.abs(left-right)>2e-12)throw Error([h,d,left,right]);
  examined++;
 }
 rows.push({h,K,J});
}
return {exact,examined,rows};
```
