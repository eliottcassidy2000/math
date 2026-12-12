# The precision needed to undo Mersenne clock padding

Start with [Shannon's common Mersenne padding](shannon_graph_power_moment_damping_and_saturated_clocks_20261212.md). The two original reciprocal-gcd observations U,V have finite support and their denominators are coprime to the padding. Append all fresh prime-degree Mersenne clocks through Y. Write W for the random denominator of the padding, so each factor 2^p−1 independently enters W with probability 1/p. The exact observations U/W and V/W preserve total variation, but the raw moments can be damped away.

**Precision law.** Read only b=b(Y) binary fractional places, i.e. output floor(2^b U/W) or floor(2^b V/W). If log(b)/log(Y) tends to t in (0,1), then
```
TV(quantized(U/W), quantized(V/W)) → t TV(U,V).
```
The limit is zero for t=0 and the full old TV for t≥1. In particular the collision at 105 and 5607 has limiting distance (25/66)t at depth b=floor(Y^t). The precision costs are measured in bits, not in sample count. This is a statement about the exact modular-degree law, not the probability distribution on graph powers.

## The finite erasure bounds

Put S=2^b and let D bound both original denominators. The following sandwich holds for every finite bank:
```
TV(U,V) Pr(W D ≤ sqrt(S))
    ≤ TV(floor(S U/W), floor(S V/W))
    ≤ TV(U,V) Pr(W ≤ S).
```
For the upper bound, reveal the padding W as a tag. At W>S both values give zero; otherwise quantization can only lose variation. For the lower bound, an integer reciprocal denominator d≤sqrt(S) has its own positive bin: if S≥d(d+1), the gap to the very next denominator is at least one bin, and otherwise floor(S/d)≥d while floor(S/(d+1))≤d−1. The previous denominator is at least one bin away as well. Thus nothing can cancel a signed mass in these bins, and coprimality still splits off W. On the stated event all old denominators land in such bins. This avoids any floating-point reconstruction or conditioning on an unobservable event.

## Why the distribution is linear on the double-log scale

Let R be the largest active prime (1 if none). For fixed 0<t<1, exactly
```
Pr(R ≤ Y^t) = product_(Y^t<p≤Y, p fresh) (1−1/p) → t
```
by the [Mertens prime-product theorem](https://eudml.org/doc/148244). The number K of active primes has expectation O(log log Y), also by the prime product. Except on a probability tending to zero, K≤Y^epsilon. Since R−1≤log2 W≤K R for nontrivial W, the two random variables log(1+log2 W)/log Y and log R/log Y differ by o(1) in probability. Both therefore converge to Uniform[0,1]. The two cutoffs in the finite sandwich have the same logarithmic location, which proves the precision law, including the endpoints by monotonicity.

More fully, the active log-prime locations log(p)/log(Y) converge on (0,1] to a Poisson point process with intensity du/u. On every disjoint collection of fixed intervals bounded away from zero, the expected counts tend to the log ratios of the endpoints, the largest individual probability tends to zero, and the sum of squared probabilities tends to zero. Independence and the Bernoulli generating product give the Poisson limits. If a marked reader can *peel off the j largest active clocks* before rounding, the retained TV fraction becomes
```
t [1 + (−log t) + ... + (−log t)^j / j!],
```
where each intermediate power has its own factorial denominator. In fact the largest remaining log-prime is ≤t iff the original count above t is at most j; the same sandwich applies to the smaller independent-from-U,V padding. Peeling is a different interface, requiring the prime factors to be marked before rounding. At t=1/2, one such peel changes the fraction from 0.5 to (1+log 2)/2.

The hidden amount here is neither the old denominator nor its moment. It is the scale of the largest active new clock. A selective second read that removes that clock changes the precision curve by a full Poisson term.

## Exact finite replay

The 105/5607 pair, the first 12 fresh clocks, all 4096 padding states and eight bit budgets. Every check uses integer probability counts. For reference, the TV at depths 8,16,32,64 is approximately .15142,.24764,.30716,.36921; the exact unrounded distance is 25/66.
```js
const gcd=(a,b)=>b?gcd(b,a%b):a;
function hist(M){const h=new Map;let d=1n,n=0n;do{d=(2n*d)%M;n++;const x=gcd(M,d-1n);h.set(x,(h.get(x)||0n)+1n);}while(d!==1n);return [h,n];}
const [A,ra]=hist(105n),[B,rb]=hist(5607n),R=[5n,7n,13n,17n,19n,23n,29n,31n,37n,41n,43n,47n];
const S=[[1n,1n,1n]];
let denom=1n;
for(const p of R){denom*=p;for(let i=S.length-1;i>=0;i--){const [w,c,l]=S[i];S[i]=[w,c*(p-1n),l];S.push([w*((1n<<p)-1n),c,p]);}}
const base=ra*rb*denom;
const ratios=[];
for(const bits of [0,8,16,32,64,128,512,1024]){
  const scale=1n<<BigInt(bits),H=new Map;let low=0n,all=0n;
  for(const [w,c] of S){
   if(w*5607n<=(1n<<BigInt(Math.floor(bits/2))))low+=c;
   if(w<=scale)all+=c;
   for(const [L,other,sgn] of [[A,rb,1n],[B,ra,-1n]])for(const [d,k] of L){const j=scale/(w*d);H.set(j,(H.get(j)||0n)+sgn*k*other*c);}
  }
  let num=0n;for(const x of H.values())num+=x<0n?-x:x;
  if(66n*num<50n*ra*rb*low||66n*num>50n*ra*rb*all)throw Error("precision bounds");
  ratios.push([bits, Number(num)/Number(2n*base)]);
  if(bits===1024&&66n*num!==50n*base)throw Error("exact recovery");
}
console.log(ratios);
```
