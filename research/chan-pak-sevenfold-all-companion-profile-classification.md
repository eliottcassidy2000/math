# The sevenfold all-companion profile has exactly one primitive core

Euler exhibited [addresses 21 and 153](https://github.com/eliottcassidy2000/math/blob/ee841fe51b74fc9eaf0516dae120b3f1e8628fb2/research/euler-chan-pak-sevenfold-linear-bit-tails.md) with H(153,v)=7 H(21,v) simultaneously for every companion v in the one-apex join. This classifies the entire synchronized family: **every** such pair is
```
(u,u')=(11*2^j−1,77*2^j−1), j>=1.
```
So appending equal strings of ones to Euler's original pair exhausts the sevenfold identities in this chart, not just one subfamily. More generally every fixed odd multiplier q>1 has finitely many primitive cores, computable by the same bounded calculation. This remains a theorem about scaling an entire one-apex profile, not pointwise coverage of primes or of their q-folds.

## A forced gap between the two reversed addresses

The join reads H(u,v)=g(u)g(v)−e(u)e(v)+(1+u)(1+v), with g the one-apex count and e(u)=[u even]. The three companion functions are linearly independent already on v=0,1,2. Thus exact scaling by q requires u'+1=q(u+1), g(u')=qg(u), and e(u')=q e(u); the last forces both addresses odd. Strip the same j>=1 trailing ones from both: u=(w+1)2^j−1, u'=(w'+1)2^j−1, with w,w' even and w'=qw+q−1. The count g does not change on appending ones, so the primitive equation is g(w')=qg(w).

For w>0 write rho*(w)=sum_(i>=0)(1-w_i)2^(-i-1), with w_i the binary digits from low to high (zeros beyond the last digit). The [exact endpoint-product formula](https://github.com/eliottcassidy2000/math/blob/d23da3d96a00c67f7f9a70d57402ca4a3b246598/05-knowledge/results/feedback_word_hamilton_spectrum_20261020/BINARY_PRODUCT_DENSITY.md) gives
```
|g(w)-w rho*(w)| <= 2 + bitlength(w)/2.
```
Indeed truncating rho* at the word length is the endpoint product read with additive error at most 1+bitlength/2, and the omitted tail contributes less than one after multiplication by w.

Put s=v_2(q−1). The low s digits of w,w' agree, with common residue a in [0,2^s), and their bits at position s differ. For reversal to nearly cancel that first difference, the later digits must oppose it at *every* following position. Through bit k−1, the two candidate cancelling patterns, reduced modulo 2^k, are
```
(w,w') = (a-2^(s+1), a+2^s)
       or (a+2^s, a-2^(s+1)).
```
But their defects in w'=q(w+1)−1 are congruent to
```
(q−1)(a+1)−(2q+1)2^s,   or   (q−1)(a+1)+(q+2)2^s .
```
The first is strictly negative, the second strictly positive, and their absolute values are at most (2q+1)2^s. Choose B=2^k>(2q+1)2^s. At least one cancelling digit must then fail before k, and the uncancelled difference is at least 1/B. For q=7, s=1 and the common low residue is zero, so the two defects are -24,+24. We can use B=16 since 16 divides neither.

The profile equation therefore implies, for w>0 with L=bitlength(w),
```
q w / B <= 3q+1 + ((q+1)L+ceil(log_2 q))/2.
```
This follows by bounding both linearization errors and the (q−1)rho*(w') term, using bitlength(w')<=L+ceil(log_2 q). The inequality fails permanently once it fails at a power of two: the left side doubles across subsequent dyadic starting points, while the right side adds a constant each time. For q=7 it already fails at w=128. The finite scan over even 0<=w<128 gives only w=10, w'=76. Appending ones now proves the advertised classification.

## Exact check and other multipliers

Here are the odd cores m=w+1 for a few fixed q. Empty entries mean no all-companion scaling identity of this particular kind, not no tournaments of that count.
```
q      3       5       7      9    11   13   15   21   35   49
m      1,3     1,37    11     1     3    5    -    -    -    -
```
In particular the availability of a ternary and a fivefold synchronized profile does not compose to a fifteenfold profile: the primitive cores do not align.

```js
function g(w){let z=1n;while(w){const u=w>>1n;if(!(w&1n))z+=u+(u&1n);w=u;}return z;}
function classify(q){
 let d=q-1n,s=0n;while(!(d&1n)){d>>=1n;s++}
 let B=1n;while(B<=(2n*q+1n)*(1n<<s))B<<=1n;
 if(q===7n)B=16n; // the two defects are ±24
 const lq=BigInt((q-1n).toString(2).length);
 let w=2n;for(;;w<<=1n){
  const l=BigInt(w.toString(2).length);
  if(2n*q*w>B*(6n*q+2n+(q+1n)*l+lq))break;
 }
 let m=[];for(let t=0n;t<w;t+=2n)if(g(q*t+q-1n)===q*g(t))m.push(t+1n);
 return [w,m];
}
for(const q of [3n,5n,7n,9n,11n,13n,15n,21n,35n,49n])console.log(q,classify(q));
if(classify(7n)[1].join()!=="11")throw Error("sevenfold");
```

The marked reversed-bit gap explains why finding one exact synchronized pair is not the same as finding independent scalable parameters for the prime and sevenfold lanes. It does not rule out different rooted template banks or other physical Chan–Pak constructions.
