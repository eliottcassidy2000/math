# The full signed packet depth profile recovers its mixed valuation histogram

Let p be prime. For marked lengths ℓ_i>0, i=1…r, put Y=X−1 and
```
F(Y) = product_i ((1+Y)^ℓ_i−1) / Y,
d_s = least index of a coefficient of F nonzero mod p^s.
```
In the signed linear collar, d_s is the deepest compact lift. The [first break](https://github.com/eliottcassidy2000/math/blob/b952dbcb8835139a74db542468519e417ecc765a/research/gilbreath-signed-plateau-packets-extra-digit-and-first-break.md) and [second break](https://github.com/eliottcassidy2000/math/blob/836cca675a9d61791275d21b4dae0ca508376582/research/gilbreath-signed-packet-second-break-digit.md) are single-phase results. With mixed phases the **entire depth profile determines, and is determined by, the histogram of the valuations a_i=v_p(ℓ_i)**. It does not recover the unit parts. Two distinct histograms can have the same full depth up to arbitrarily high precision, even though they split at a prescribed next layer.

## Exact recovery by the marked Newton polygon

Let c_j=#{i:a_i≥j} for j≥1, D_j=p^(j−1)(p−1), and S=sum_i a_i. The nonunit factors for the local germ of F are exactly
```
Y^(r−1) · product_{j≥1} Φ_(p^j)(1+Y)^c_j.
```
Indeed if ℓ_i=p^a u, the quotient by X^(p^a)−1 has value u at Y=0 and is a unit modulo each p^s. This proves the forward direction at every precision. The monic prime-power cyclotomic polynomial in Y has constant p; all coefficients below D_j are divisible by p, since it reduces to Y^D_j. Thus for t>0 its minimum coefficient weight v_p+b·t is min(1,tD_j), where b is the degree. These weights add under products: pick the lowest degree realizing the minimum in each factor; at their sum the extremal product term is unique among weight-minimizing terms, and cannot cancel. Units with integral coefficients and unit constant have weight zero.

Consequently the support function is
```
W(t)= (r−1)t + sum_j c_j min(1,D_j t).
```
But the profile alone determines it:
```
W(t)= min_s [(s−1)+t d_s].
```
For one direction the first surviving coefficient at precision s has valuation at most s−1. For the other, a coefficient of valuation v in degree b implies d_(v+1)≤b. Only s≤S+1 is necessary, since the coefficient at the lowest possible degree r−1 has valuation exactly S. If r is known, stop when d_s first reaches r−1. Without r the eventual minimum still gives r−1. The jump in slope at t=1/D_j gives c_j D_j. Subtract successive c_j to recover the positive valuation multiplicities, and subtract c_1 from r to recover the valuation-zero multiplicity. Equivalently the slopes −1/D_j of the lower Newton boundary have horizontal lengths c_j D_j. This reconstructs the histogram even when Taylor cancellations above that boundary change individual split levels.

## Arbitrarily delayed split, with explicit first visible depth

For each k≥0, compare packet A with p·p^k valuation-zero factors and p^k valuation-two factors, and B with (p+1)p^k valuation-one factors. Both have (p+1)p^k endpoints and binary-analogue depth D−1, D=(p²+p)p^k. Use unit lengths p^a to realize the marks. Their denominators are a single common Y; write their numerators as the p^k-th powers of `Y^p ((1+Y)^(p²)−1)` and `((1+Y)^p−1)^(p+1)` respectively. The bases are both `Y^(p²+p)` modulo p, so raising to a p^k-th power makes both monomial modulo p^(k+1). At precision k+2 the exact losses from D−1 are:
- for p=2 and k≥1: A loses 4, B loses 2;
- otherwise: A loses p²−p, B loses p−1.

For the break, write each phase as `Z=Y^N+pH` with first visible degree of H equal to N/p. The positive-j expansion terms of Z^R have valuation at least `v_p(R)+j−v_p(j)` in their scalar factors. At the indicated precision only j=1, and potentially j=2 when p=2, can be visible. The latter is visible exactly when R is even for the two powers in this example. Its smallest degree is then strictly lower than that of j=1. These give the stated two losses. This is a first-precision separation of genuinely different valuation types, not just a rearrangement of endpoint labels.

The construction pairs the [marked integral jet](https://github.com/eliottcassidy2000/absolute-shtuka/blob/01c4202c3b7130c639d4042389980f87ee2d73ea/sources/project04-marked-pencil-exact-two-grade-smith-thickness.md), [dyadic pair missing module](https://github.com/eliottcassidy2000/math/blob/860b65c2936249ef1f35962f7d26f5f9033c26f0/research/lonely-runner-dyadic-pair-cokernel-and-escaping-primes.md), and [marked local atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/cards/kaczynski-observation-gluing-atlas.md) with the collar observation. Unlike a scalar determinant, the weighted degree support records where each local factor first costs a digit. This remains a theorem about the signed finite-support collar, not about the nonlinear leading column.

```js
function mul(A,B,m){
 const C=Array(A.length+B.length-1).fill(0n);
 for(let i=0;i<A.length;i++)for(let j=0;j<B.length;j++)C[i+j]=(C[i+j]+A[i]*B[j])%m;
 return C;
}
function depth(p,s,A){
 const m=BigInt(p)**BigInt(s);let C=[1n];
 for(const a of A){
  const N=p**a;let c=1n,B=[0n];
  for(let j=1;j<=N;j++){c=c*BigInt(N-j+1)/BigInt(j);B.push(c%m);}
  C=mul(C,B,m);
 }
 return C.findIndex(x=>x!==0n)-1;
}
for(const p of [2,3,5])for(let k=0;k<=(p===5?1:2);k++){
 const z=p**k,A=[...Array(p*z).fill(0),...Array(z).fill(2)], B=Array((p+1)*z).fill(1), d=z*(p*p+p)-1;
 for(let s=1;s<=k+1;s++)if(depth(p,s,A)!==d||depth(p,s,B)!==d)throw Error('early');
 const l=p===2&&k>0?4:p*p-p, l2=p===2&&k>0?2:p-1;
 if(depth(p,k+2,A)!==d-l||depth(p,k+2,B)!==d-l2)throw Error('break');
}
```
