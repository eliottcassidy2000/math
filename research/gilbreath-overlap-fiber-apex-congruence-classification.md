# Exact seed-congruence classification for overlap-fiber apex reads

The [two-layer prime-window obstruction](https://github.com/eliottcassidy2000/math/blob/eaff8172762de4428f04acb868b0d0319650a72b/research/gilbreath-oriented-overlap-fibers-and-sharp-seed-pools.md) distinguishes the cases at depths 27 and 127 for parity. There is an all-modulus classification when the full named overlap correction is available. It includes a second, independent modulus at Mersenne-prime depths.

For depth n≥4, let A be a nonnegative tape of length n+1. Suppose its ordered endpoints A_0,A_n and total mass M are known. At each depth t, let m_t(j) be the adjacent minimum in that row, and write
```
T = sum_{t=0}^{n-1} sum_{j=0}^{n-1-t} binom(n-1-t,j) m_t(j).
```
It suffices to know 2T modulo the desired modulus (the named overlaps are one way of reading it). Repeatedly expanding |b−a|=a+b−2 min(a,b) gives the apex as
```
sum_j binom(n,j) A_j − 2T.
```
The seed term is determined modulo m by the endpoints and mass **if and only if** m divides
```
G(n) = gcd_{1≤j≤n−1} (binom(n,j)−n).
```
Indeed, swapping one unit between an interior site and site 1 tests each gcd generator. This necessity concerns the *seed read in isolation*: it does not require or claim that the swapped tapes have the same overlap corrections. Conversely the gcd congruence is valid for all tapes, hence also on every actual overlap fiber.

The complete classification is
```
G(n) = (p if n is a power of an odd prime p, else 1)
       × (2 if n is a power of 2 or one less than a power of 2, else 1).
```
In particular, for n=127 the apex modulo **254** is given by
```
Apex ≡ 127 M − 126(A_0 + A_127) − 2T  (mod 254).
```
For n=27 or n=81, the corresponding guaranteed modulus is 3; for n=63 it is 2. At a Mersenne prime the mod-prime and parity reads are genuinely independent. This does not turn a residue into a height bound.

## Proof of the classification

Fix a prime p dividing G(n).

* If p divides n, all the interior binomial coefficients vanish mod p. The support of (1+x)^n mod p is the product of the supports from the base-p digits of n. Its size is the product of one plus those digits. Size two holds exactly when n=p^r. For r≥2, the coefficient at j=p^(r−1) is p·binom(p^r−1,p^(r−1)−1), with the second factor nonzero mod p by its digits. Subtracting n still has valuation exactly one. For r=1, n=p≥5 and the difference at j=2 is p(p−3)/2, also valuation one.
* If p does not divide n, no interior coefficient may vanish mod p. If n≥p, the non-leading digits must all equal p−1; otherwise choosing a larger digit in one such place, with all other digits zero, gives a missing interior coefficient. In particular n≡−1 mod p. For odd p the j=2 congruence also forces n≡3 mod p, impossible. The same j=2 congruence forces n=3 if n<p, outside the range. Thus only p=2 occurs in this case. All binary digits of n have to be one, which also suffices. For n≥4 in this family n≡7 mod 8, so n(n−3)/2 has 2-adic valuation one. This rules out higher powers of 2.

## Exact replay

```js
function gcd(a,b){while(b)[a,b]=[b,a%b];return a<0n?-a:a;}
for(let n=4;n<=512;n++){
  let C=1n,G=0n;
  for(let j=1;j<n;j++){
    C=C*BigInt(n-j+1)/BigInt(j);
    G=gcd(G,C-BigInt(n));
  }
  let p=2;
  while(n%p)p++;
  let k=n;
  while(k%p===0)k/=p;
  const odd=k===1&&p!==2?p:1;
  const two=(!(n&(n-1))||!((n+1)&n))?2:1;
  if(G!==BigInt(odd*two))throw Error(n);
}
```
