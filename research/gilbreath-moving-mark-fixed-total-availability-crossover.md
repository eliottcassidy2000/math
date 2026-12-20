# A fixed total of available queries changes the moving-mark threshold

In [Euler's independent thinning window](https://github.com/eliottcassidy2000/math/blob/7b6dd18cdc9bf23324240d9c9462fc2258b142f0/research/euler-moving-mark-availability-critical-window.md), the two sides multiply. Instead fix the total number of available optional edges, uniformly among all subsets of that size. The compulsory star is intact. With side lengths a,b and M=a+b, let M+h of the 2M optional edges be available. The two sides now share the same quota.

## Exact finite law

Write W_m(s)=binom(2m,m+s)−binom(2m,m+s+2) if 0≤s≤m, and zero otherwise. The [suffix certificate and reflection count](https://github.com/eliottcassidy2000/math/blob/f3a86297b4a48f6e7277ab41daf41a9af44a30c1/research/gilbreath-moving-mark-optimal-bank-availability-threshold.md) give W_m(s) good availability masks with m+s available edges. Thus the success probability is
\[
P_{a,b}(h)=\frac{\sum_{s=0}^h W_a(s)W_b(h-s)}{\binom{2M}{M+h}}.
\]
In particular h<0 gives zero. At h=0, all available edges must be used, and the numerator is exactly C_(a+1) C_(b+1). This identifies when the earlier Catalan count actually counts *availability masks*, rather than available banks of potentially overlapping masks.

## Near the exact halfway quota: a cubic onset

Suppose a/M→α in (0,1), and put β=1−α. Uniformly for integer 0≤h=o(√M),
\[
P_{a,b}(h)\sim
\frac{16}{\sqrt\pi(\alpha\beta)^{3/2}}
\binom{h+3}{3} M^{-5/2}.
\]
Indeed for each 0≤s≤h the fraction of good masks conditional on the first shore receiving a+s edges is
\[
\frac{W_a(s)}{\binom{2a}{a+s}}
=\frac{(4a+2)(s+1)}{(a+s+1)(a+s+2)}
\sim \frac{4(s+1)}{a},
\]
uniformly, and similarly for the second. The hypergeometric probability of the split is uniformly asymptotic to 1/√(πMαβ), by Stirling, since both deviations are o(√M). Summing the factors gives \(\sum_{s=0}^h(s+1)(h-s+1)=\binom{h+3}{3}\).
In particular, fixing the total at exactly half reduces success from order M^(−1) under independent fair availability to order **M^(−5/2)**.

## Diffusive window: a coupled, truncated normal

If h/√(M/2)→λ>0 and X has law N(αλ,αβ), then
\[
M P_{a,b}(h)\longrightarrow
\frac{8}{\alpha\beta}\,
\mathbb E[X(\lambda-X)\boldsymbol1_{\{0<X<\lambda\}}].
\]
For proof, put x=s/√(M/2). On 0≤s≤h the two conditional success factors above have product, after multiplying by M, uniformly approximated by 8x(λ−x)/(αβ). Stirling uniformly at deviations O(√M) gives the hypergeometric split mass as (M/2)^(−1/2) times the N(αλ,αβ) density at x, with uniform lower-order error. Equivalently, expand the three log binomial coefficients: the exponent becomes −(x−αλ)^2/(2αβ), and the prefactor is 1/√(πMαβ). The sum is a Riemann integral over the indicated interval. For λ≤0 the M-scaled limit is zero. The λ↓0 behavior is cubic because the integral picks up \(\int_0^\lambda x(\lambda-x)\,dx=\lambda^3/6\) times the limiting normal density at zero. Unlike independent thinning, one shore cannot get a large positive surplus without consuming the other shore's surplus.

These are finite-selector measurement laws and asymptotics, not statistics of actual prime gaps.

## Exact small-case audit

The checker enumerates availability masks directly and compares all 225 small size/quota cases with the reflection convolution.

```js
const audit = ()=>{
const c=(n,k)=>{if(k<0||k>n)return 0n;k=Math.min(k,n-k);let x=1n;for(let i=1;i<=k;i++)x=x*BigInt(n-i+1)/BigInt(i);return x;};
const W=(m,s)=>s<0||s>m?0n:c(2*m,m+s)-c(2*m,m+s+2);
const G=(a,b,h)=>{let x=0n;for(let s=0;s<=h;s++)x+=W(a,s)*W(b,h-s);return [x,c(2*(a+b),a+b+h)];};
let count=0;
for(let a=0;a<=4;a++)for(let b=0;b<=4;b++){
 let z=Array(2*(a+b)+1).fill(0n);
 const pop=u=>{let n=0;while(u){u&=u-1;n++;}return n;};
 const pass=(x,m)=>{for(let i=0;i<m;i++)if(pop(x>>(2*i))<m-i)return false;return true;};
 for(let x=0;x<1<<(2*(a+b));x++)if(pass(x&((1<<(2*a))-1),a)&&pass(x>>(2*a),b))z[pop(x)]++;
 for(let j=0;j<z.length;j++){if(z[j]!==G(a,b,j-a-b)[0])throw Error([a,b,j]);count++;}
 let y=G(a,b,0)[0];if(y!==c(2*a+2,a+1)/BigInt(a+2)*(c(2*b+2,b+1)/BigInt(b+2)))throw Error("Catalan");
}
const ex=[32,256,2048].map(m=>{const [x,y]=G(m,m,0);const p=Number((x*10n**30n)/y)/1e30;return [m,p*(2*m)**2.5];});
return [count,ex];
};
if(audit()[0]!==225)throw Error('quota tally');
```

Archive draws: [four-link whole-shore masks](https://github.com/eliottcassidy2000/math/blob/863acee09cf1593f2421680a57d2dd04f925bca9/research/erdos600-four-link-forbidden-mask-census-and-sparse-rule.md) keep the total as a distinct constraint; [thirteen-wheel shadow surplus](https://github.com/eliottcassidy2000/math/blob/23701cc2fe947ab11f8b168e3f2cea5a05d07edb/research/gilbreath-thirteen-wheel-capacity-196-joint-shadow-surplus.md) requires the same source to pay every overlapping shore; [physically separated prime-wheel starts](https://github.com/eliottcassidy2000/math/blob/d4f802fce6fa84191e75a085772203577752685c/research/gilbreath-physically-marked-starts-primorial-exponent.md) likewise turns a product count into a joint count when the separation is fixed.
