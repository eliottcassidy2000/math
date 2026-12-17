# The Krawtchouk boundary pair reads one extra digit

Fix an odd prime p and precision p^e, e≥1. Use the calibrated coefficients K_d(j;m)=[z^d](1−z)^j(1+z)^(m−j). Let a,b be the least residues of j,m−j modulo p^e, and let A_e,B_e be their digits immediately above that precision. Then
```
K_(p−1) = K_p = 0 mod p^e    iff    a+b<p−1 and A_e=B_e.
```
This completes the boundary of the [low-degree consecutive-pair theorem](https://github.com/eliottcassidy2000/math/blob/79d913ad0cc255b66e0be561d48f898c73181924/research/littlewood-krawtchouk-consecutive-pair-all-padics.md). At this boundary the second probe sees one digit *farther* than its stated precision, but only the equality of that digit in the two exponents.

For known m, put t=m mod p^e and M_e=floor(m/p^e) mod p. If t≥p−1 there are no blind shells. Otherwise their exact count is
```
(t+1) [floor(m/p^(e+1)) + 1_(M_e even)].
```
Indeed the low digits sum to t with no carry, so a is arbitrary in [0,t]. At the next position A_e must be B_e, hence the unique solution A_e=(M_e/2 mod p). It lies at or below M_e exactly for even M_e, and in that case the low residues a≤t fit in the top partial block too.

## Boundary gradient and the extra digit

Mod p the degree-(p−1) formula from the [one-digit test](https://github.com/eliottcassidy2000/math/blob/c18ebd61fddbe3f424506e4221a71ebd0a396ced/research/littlewood-krawtchouk-two-probe-all-digit-thresholds.md) forces a₀+b₀=s≤p−2. Set f=(1−z)^a₀(1+z)^b₀. If exponents are a₀+p^k A and b₀+p^k B with k≥1, the order-p^k correction to coefficient p−1 is αA+βB, where
```
α=∫_0^1 f(z) dz,    β=∫_(−1)^0 f(z) dz              over F_p.
```
These are formal polynomial integrals, valid since s+1<p. To see the identities, expand the two truncated finite logs as in the low-degree theorem and use 1/(p−1−i)=−1/(i+1) in F_p. In particular
```
α+β = 2^(s+1) a₀! b₀! / (s+1)! ≠ 0 mod p.
```
This is the elementary beta integral after a linear change of variable; all denominators are units.

At degree p, `binom(p^k,p) ≡ p^(k−1) mod p^k` while each positive degree below p contributes a multiple of p^k. Thus
```
K_p ≡ p^(k−1)(B−A) mod p^k.
```
For k from 1 through e−1, its vanishing gives A=B mod p, and the degree-(p−1) correction at precision p^(k+1) then gives (α+β)A=0. So those higher digits are both zero. At k=e only the degree-p test supplies a further condition: the next two digits agree. Conversely the same expansions show that these conditions suffice.

## One boundary read alone

If K_(p−1) alone is tested at precision p^e, each allowed lower digit pair has exactly p^(e−1) zero lifts as a pair of exponent residues. More precisely, for each compatible lift of the imbalance j−(m−j), there is exactly one lift of the total m preserving zero. At each step fixing the change of imbalance leaves the diagonal direction A=B free, where the coefficient responds by the unit α+β. This does **not** assert the same count at fixed total m, where the relevant derivative is α−β and can vanish.

```js
function C(n,k){let v=1n;for(let i=1;i<=k;i++)v=v*BigInt(n-i+1)/BigInt(i);return v;}
for(const p of [3,5,7])for(const e of [1,2]){
 const M=p**e,Q=M*p;
 for(let a=0;a<Q;a++)for(let b=0;b<Q;b++){
  const c=d=>{let z=0n;for(let i=0;i<=d;i++)z+=(i%2?-1n:1n)*C(a,i)*C(b,d-i);return z%BigInt(M);};
  if((c(p-1)===0n&&c(p)===0n)!==(a%M+b%M<p-1&&Math.floor(a/M)===Math.floor(b/M)))throw Error([p,e,a,b]);
 }
}
```
