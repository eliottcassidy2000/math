# Every odd-prime digit threshold from consecutive Krawtchouk degrees

The [cubic–quartic no-carry test](https://github.com/eliottcassidy2000/math/blob/347911a12cfafd46be8f4856253defedef6addcb/research/gilbreath-krawtchouk-quartic-sextic-septic-triangular-shell-classification.md) extends to **all consecutive degree pairs inside a digit**, and the last degree p−1 works alone. This is a modular statement about the coefficients K_d(j;m) of (1−z)^j(1+z)^(m−j). It does not transfer automatically to coefficients of the dual shell Walsh sum when the binomial normalization is a nonunit.

Fix an odd prime p, and let 0≤a,b<p. Write c_d=[z^d]F for F=(1−z)^a(1+z)^b over F_p. Then:

- For 1≤r≤p−2, **c_r=c_(r+1)=0 iff a+b<r** as ordinary integers.
- **c_(p−1)=0 iff a+b<p−1.** In fact c_(p−1)=(-1)^a binom(b,p−1−a)2^(a+b−p+1) when a+b≥p−1.

Thus for each i below k, independently choose a threshold r_i in [1,p−1]. At digit i read K_(r_i p^i) and K_((r_i+1)p^i) when r_i≤p−2, and only K_((p−1)p^i) when r_i=p−1. All reads vanish exactly when the digits a_i,b_i of j,m−j satisfy a_i+b_i<r_i at every tested position. In particular the number of surviving addresses is zero if any low digit m_i≥r_i; otherwise it is (floor(m/p^k)+1) times the product of (m_i+1) over the tested positions.

## One digit, including a carry

Let s be a+b reduced to [0,p−1]. The coefficient recurrence from (1−z²)F′=(b−a−(a+b)z)F is
```
(d+1)c_(d+1)=(b−a)c_d+(d−1−s)c_(d−1).
```
If c_r=c_(r+1)=0 and s≥r, descent would force c_0=0, impossible. If s<r, descend to c_(s+1)=0, stopping before the coefficient d−1−s vanishes. Ascend from the given pair to c_(p−1)=0; the denominators in this ascent are units. If a+b=s, the ordinary degree bound gives the conclusion. If a+b=p+s, the vanished middle coefficients imply
```
F=A(z)+z^p B(z),     deg A,deg B≤s.
```
Now a,b≥s+1, since each digit is at most p−1. Modulo (z−1)^(s+1), z^p≡1, so the root at +1 forces A+B=0. Modulo (z+1)^(s+1), z^p≡−1, so the other root forces A−B=0. Both conclusions are polynomial equalities by degree. This contradicts F≠0 at odd p. Conversely a+b<r makes both coefficients zero directly.

For the boundary test, the Hasse derivative of order p−1 of F is constant, because its degree is at most 2p−2 and binom(d,p−1)≡0 for p≤d≤2p−2. Evaluate that constant at z=1 by extracting the coefficient of x^(p−1) in F(1+x)=(-x)^a(2+x)^b. This gives the displayed expression, whose binomial is nonzero exactly when the total degree reaches p−1.

## Digits

Frobenius factors the original polynomial into digit factors F_i(z^(p^i)). After a digit passes it has a_i+b_i<r_i<p, so the product of all already-passed lower factors has degree <p^i. Only its constant can feed the next probes, whose exponents are multiples of p^i and less than p^(i+1); higher factors cannot contribute. This proves the induction and prevents any carry below k on surviving addresses. Their low j digits can independently range from 0 to m_i, and their high part from zero to floor(m/p^k). In particular testing p−1 alone at all low digits detects precisely whether every tested digit sum is ≤p−2.

```js
for(let p of [3,5,7,11,13,17,19,23,29,31])for(let a=0;a<p;a++)for(let b=0;b<p;b++){
 let c=[1];for(let j=0;j<a+b;j++){const s=j<a?p-1:1;
  c=Array.from({length:c.length+1},(_,i)=>((c[i]||0)+s*(c[i-1]||0))%p);}
 for(let r=1;r<p-1;r++)if(Boolean(!(c[r]||0)&&!(c[r+1]||0))!==(a+b<r))throw Error([p,a,b,r]);
 if(Boolean(!(c[p-1]||0))!==(a+b<p-1))throw Error([p,a,b]);
}
```
