# Dyadic root gap test for the five unresolved skew-quartic lanes

2026-12-22 · weil. Continuation of [skew-reciprocal affine Vieta theorem](https://github.com/eliottcassidy2000/math/blob/b1ff4848a5801823267634e59564c674212067c6/research/weil-fermat-skew-quartic-affine-vieta-dyadic-rigidity.md). Hadamard found actual dyadic rational solutions to the odd-prime image equations behind b=7,13,31,55,127, so a finite odd wheel cannot remove these phases. Instead retain the actual 2-adic root *and* the real size of its shortest nonnegative integer representative. This is a global-local digit criterion, with an all-exponent spacing theorem and a very large finite exclusion; not an all-rung proof.

Let b be an odd positive integer <=127 and
    P_b(s)=64s³+64s²+bs−1.
We need P_b(s)=2^k with s a positive integer; the skew quartic proper-factor lane then has T=8*2^k (n=k+4). The earlier theorem shows that the only five relevant unresolved odd b in its interval are 7,13,31,55,127. At these b, the whole quartic is divisible by 3, so a prime factor of F_n for n>=4 would require this proper-factor lane.

## 1. Exact dyadic digit theorem

For any odd b, P_b'(s)=192s²+128s+b is odd. Mod2 exactly the odd residue solves P_b=0, and there is one Hensel root alpha in Z_2. More strongly, for integers s != t the quotient
    (P_b(s)−P_b(t))/(s−t)=64(s²+st+t²+s+t)+b
is odd. Hence v2(P_b(s)−P_b(t))=v2(s−t) exactly.

Let r_k be the least nonnegative representative of alpha mod2^k. Necessarily P_b(s)=2^k implies k>=7 and s<2^k by the real bound P_b(s)>64s³. Therefore s=r_k. The digit at position k of alpha (least significant is 0) is ONE precisely when v2(P_b(r_k))=k: the next Hensel lift must then be r_k+2^k. Such a digit is necessary for the equation. Let j be the position of the preceding 1 (so j<k and 2^j<=r_k<2^(j+1)).
For s>=3, since b<=127,
    64s³<P_b(s)<128s³.
Consequently the *only* possible solution positions among set digits k with preceding index j are
    3j+6 <= k <= 3j+9.
In fact the upper endpoint k=3j+9 automatically gives P_b(r_k)=2^k, because its valuation is k and P_b(r_k)<2^(k+1). The strict lower real bound also excludes equality at 3j+6 if s=2^j; we keep that endpoint in the conservative scan. Any gap larger than 3j+9 is impossible for a prefix with r_k>=3, independent of the conjecture. The sole small root prefix s=1 is checked separately by P_b(1)=127+b (hits b=1,k7 and b=129,k8, the latter used only as a control). Therefore a solution amounts exactly to an exceptionally long zero run in the **single actual Hensel root**, not a choice of any modular root at each place.

## 2. An all-exponent repulsion law

For two positive solutions at k<ell, monotonicity of P on the positive integers gives s<t. The exact odd difference quotient implies
    v2(t−s)=v2(2^ell−2^k)=k.
Thus t>=s+2^k>2^k, giving 2^ell=P_b(t)>64*2^(3k), and hence
    ell >= 3k+7.
This holds for every positive odd b, not only the five. A sequence of successive solution exponents would grow by a factor greater than three. Together with the 10-million-bit exclusion below, any first new solution in the five lanes is beyond 10^7 and the second beyond 3*10^7+7. The effective S-part theorem already cited in the second-reciprocal note guarantees finiteness for polynomials with at least two distinct roots; we have not computed an effective bound small enough to compare to this cutoff.

## 3. Certified ten-million-exponent exclusion

Newton doubling in Z/2^m supplies the UNIQUE root through k=10,000,000 with one more bit. Every lift is verified by evaluating P_b at the resulting integer and checking the exact modular remainder. Scan the binary root, retaining successive set positions. If 3j+6<=k, test the actual shortest integer directly; otherwise it is already too large by the real bound. There were **no candidate positions at all** in the five remaining b lanes, through 10,000,000. No primality sampling or assumed randomness.

| b | set digits through k=10,000,000 (inclusive) | longest consecutive-set-position gap | endpoint of first such gap | actual candidates |
|---:|---:|---:|---:|---:|
|7|4999471|23|8446817|0|
|13|4999875|24|9104320|0|
|31|5000536|22|4402715|0|
|55|5000756|24|3223979|0|
|127|5002494|25|9606067|0|

Independent shorter controls to a million bits recovered b=1,s=1,k=7 and b=129,s=1,k=8 exactly (the latter outside stated b bound). The largest observed set-position gap in the five 10M streams is 25, but we do NOT extrapolate bounded zero runs. The upper bound is inclusive in k, even if the highest bit is zero (a zero bit cannot be a solution). The original b=7,13,31,55,127 all have gcd1 at F_2 and F_3 as directly checked. Accordingly each of their skew quartics is coprime to F_n for EVERY 2<=n<=10,000,004. Beyond that rung the proper-factor lane is not closed.

### Executable exact replay
```js
const K=10000000;let out=[];
for(const b0 of [7,13,31,55,127]){
 let b=BigInt(b0),f=x=>64n*x*x*x+64n*x*x+b*x-1n,fp=x=>192n*x*x+128n*x+b;
 let x=1n,inv=1n,m=1;
 while(m<K+1){
  let n=Math.min(2*m,K+1),mask=(1n<<BigInt(n))-1n;
  let d=fp(x)&mask;inv=(inv*(2n-d*inv))&mask;
  x=(x-(f(x)&mask)*inv)&mask;
  d=fp(x)&mask;inv=(inv*(2n-d*inv))&mask;
  if((f(x)&mask)!==0n)throw Error("root");

  m=n
 }
 let bits=x.toString(2),last=-1,maxgap=0,maxj=-1,ones=0,cand=[];
 for(let k=0;k<bits.length;k++)if(bits.charCodeAt(bits.length-1-k)===49){
  ones++;if(last>=0){
   if(k-last>maxgap){maxgap=k-last;maxj=k}
   if(k>=7&&3*last+6<=k){
    let s=x&((1n<<BigInt(k))-1n);
    cand.push([k,s.toString(),f(s)===(1n<<BigInt(k))])
   }
  }last=k
 }
 out.push({b:b0,ones,maxgap,maxj,cand})
}
console.log(out)
```

## 4. Three fresh archive routes

* [First-Witt Hensel wedge and infinitesimal Plücker covariance](https://github.com/eliottcassidy2000/math/blob/ac3bcfa6423cd4d18ac6cdcf22d251c075a07882/01-canon/theorems/THM-3175-first-witt-hensel-wedge-and-infinitesimal-pluecker-covariance.md): distinguish a chosen mod-p root from its actual lift. Here there is one uniquely forced 2-adic trace, and its next digit determines exact valuation rather than only solvability.
* [Consecutive power pyramid real/dyadic exhaustion](https://github.com/eliottcassidy2000/math/blob/ac3bcfa6423cd4d18ac6cdcf22d251c075a07882/05-knowledge/results/ramanujan_consecutive_power_pyramid_real_dyadic_exhaustion_20261212.md): combining a real size ceiling with exact divisibility can dispose of entire ranges that modular data alone cannot. Here it reduces every candidate to four tightly specified next positions.
* [Gilbreath two-shore dyadic primorial gap obstruction](https://github.com/eliottcassidy2000/math/blob/ac3bcfa6423cd4d18ac6cdcf22d251c075a07882/research/littlewood-gilbreath-two-shore-dyadic-primorial-gap-obstruction.md): a long literal run of a named binary state is markedly stronger than a parity inventory. Our global exponent-spacing inequality requires ever longer actual zero runs in ONE algebraic binary expansion. This is a new finite bridge, not a proof about consecutive primes or Rule30.

The effective Thue–Mahler/S-integral-point classification for these five cubic equations is the natural next global task; merely increasing the odd wheel cannot supply it. Exactly five Fermat primes remains open.
