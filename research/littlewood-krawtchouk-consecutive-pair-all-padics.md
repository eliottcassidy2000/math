# Two low-degree Krawtchouk reads have no extra p-adic blind lifts

Let p be odd, 1≤r≤p−2, e≥1, and put K_d(j;m)=[z^d](1−z)^j(1+z)^(m−j). Write a=j mod p^e and b=(m−j) mod p^e using least nonnegative representatives. Then
```
K_r(j;m) = K_(r+1)(j;m) = 0 mod p^e   iff   a+b<r.
```
Thus their common blind addresses have **no nonzero higher digits** up to the tested precision. This strengthens the [mod-p consecutive-pair result](https://github.com/eliottcassidy2000/math/blob/c18ebd61fddbe3f424506e4221a71ebd0a396ced/research/littlewood-krawtchouk-two-probe-all-digit-thresholds.md); it uses the *same degrees* at higher precision, not degrees multiplied by p. The number of blind shells is zero if s=m mod p^e is ≥r, and otherwise (s+1)(floor(m/p^e)+1). This addresses the K_r normalization, not automatic transfer to a dual coefficient with a nonunit normalization.

## Linearizing the next precision

Induct on e, the cited result giving e=1. Suppose the two coefficients vanish mod p^(k+1), k≥1. By induction the exponents are a₀+p^k A and b₀+p^k B, with a₀+b₀=s₀<r and 0≤a₀,b₀<p. Work below degree p. For 1≤i<p,
```
binom(p^k,i) ≡ p^k (−1)^(i−1)/i mod p^(k+1).
```
Consequently the original polynomial is congruent, in degrees below p, to
```
f + p^k f·(A L_- + B L_+),
f=(1−z)^a₀(1+z)^b₀,
L_- = −Σ_(i=1)^(p−1) z^i/i,
L_+ = Σ_(i=1)^(p−1) (−1)^(i−1) z^i/i.
```
The low polynomial f vanishes at the two queried degrees exactly, not just modulo p. Let h be f(A L_-+B L_+) truncated before degree p over F_p. The last-digit condition is h_r=h_(r+1)=0.

Taking a derivative before degree p−1 gives
```
(1−z²)h′ − (b₀−a₀−s₀z)h
  ≡ f[(B−A)−(A+B)z] mod z^(p−1).
```
The right side has degree at most s₀+1. In degrees d≥s₀+2 this is the homogeneous Krawtchouk recurrence. From the two consecutive zero coefficients it propagates backward to degree s₀+1 and forward to p−1, using only unit coefficients at the steps taken. Thus deg h≤s₀. Both sides in the last display now have degree ≤s₀+1≤p−2, so the congruence is an exact polynomial identity. Dividing by (1−z²)f yields
```
(h/f)′ = A/(z−1) + B/(z+1).
```
A rational derivative has no simple-pole residue (differentiate its Laurent series). Hence A=B=0 mod p. This proves the inductive implication. Conversely if the exponent residues already have sum below r, the omitted multiples of p^e do not affect coefficients of degrees 1,…,p−1 modulo p^e, and the low-degree polynomial cannot reach either query.

The same argument shows that once the low digits a₀,b₀ are known and sum to less than r, the two next digits at any lifted precision can be decoded by an invertible 2×2 linear map, after subtracting the known lower-digit contribution. The key is the two distinct rational poles, not a generic rank assumption.

## Exact checks at precision p²

```js
for(let p of [3,5,7,11,13]){
 const M=p*p, mod=x=>(x%M+M)%M, inv=Array(p).fill(0);
 for(let i=1;i<p;i++){let x=1;while(i*x%M!==1)x++;inv[i]=x;}
 for(let a=0;a<M;a++)for(let b=0;b<M;b++){
   const c=[1];
   for(let d=0;d<p-1;d++)c.push(mod(inv[d+1]*mod((b-a)*c[d]+(d-1-a-b)*(c[d-1]||0))));
   for(let r=1;r<p-1;r++)if((!c[r]&&!c[r+1])!==(a+b<r))throw Error([p,a,b,r]);
 }
}
```
