# Physical return tails tune every higher power of selected odd clocks

The [physical-tail construction](https://github.com/eliottcassidy2000/math/blob/a458941c3ab3e5e9fc296490a78f7670aa9a05e2/research/chan_pak_physical_return_tail_tunes_exceptional_odd_prime_clocks_20261214.md) preserves the intrinsic unit-weight ascent statistic and changes the weights (A,B) of the two return channels. Its exceptional first-power rule is not by itself the higher-power rule. On higher pure clocks one of the two first-power branches vanishes completely, and the other persists at every precision. In particular the physical 7-tail remains exceptional at 49 and 343, with a different first visible order from the 17- or 19-tail. This is a statistic of actual strong tournaments, not an enlargement of their ordinary Chan–Pak target counts.

Write the signed marked histogram as
```
 Δ=(1−X)^d V(X),   V=A(4X)^d+B X(6(2+3X))^d.
```
Let p≥7, q=p^e, b=q/p, φ=q−b, k=max(0,floor((d−b)/φ)) and r=d−kφ. First assume A,B units at p and put δ=B/A mod p. For e≥2 the exact common p-content exponent after cyclic binning mod q is
```
  k + 1[r=q−1 and δ=−1].
```
Thus the extra digit, when the physical tail satisfies δ=−1, occurs first at depth q−1 and repeats every φ. At e=1 the other original branch remains, namely r=q−2, δ=−15/2, and 2d≡5 mod p. That branch does **not** lift with any unit physical tail and the unweighted return statistic. On a mixed clock q·m with m>1 prime to p, the content exponent is zero under the same unit hypotheses.

## Why the high-power rule changes

Use the [pure-clock reduction of the cyclic factor](https://github.com/eliottcassidy2000/math/blob/873663a9e990e2786a8f242c447d224f25cedd0d/research/gilbreath_cyclic_apex_trade_all_prime_power_digits_and_support_20261214.md) and the [weighted-seam analysis](https://github.com/eliottcassidy2000/math/blob/a904932ef293ba77c26f7fd4c11149dbf24bcfac/research/ramanujan_chan_pak_weighted_return_mark_prime_power_clocks.md). Mod p, Y=1−X has nilpotence q, and after dividing its d-th power by p^k its first nonzero degree is r. Near X=1 the bracket V has order s=0 unless (2/15)^d=−δ. In the latter case s=1 unless 2d≡5 mod p, in which case s=2: the second logarithmic derivative is −3/5. Thus an extra digit requires r+s≥q. If r=q−2 and e≥2, then d≡−2 mod p and the double-root test would force p|9. No prime in scope qualifies. If r=q−1 then d≡0 mod p−1, making the cancellation condition exactly δ=−1. For e≥2 we also have d≡−1 mod p, so the root is **double exactly at p=7**, and simple elsewhere.

To see all these gains are exactly one digit, expand V in powers of Y. Its first s coefficients are divisible by p, and its coefficient at Y^s is a unit. After dividing Δ by p^(k+1), the unit term at Y^(d+s) has first reduced degree b+r+s−q, which is b or b+1. The terms of degree below d+s whose coefficients were divisible by p reduce either to zero or to orders at least r. All higher terms have strictly greater reduced order or vanish. Here b+1<q−2 for p≥7, so no cancellation at that first degree is possible. In particular the physical higher 7-clock first shows its surviving digit at order b+1, not b. On a mixed clock, at any nontrivial prime-to-p root the bracket cannot vanish to order three (the numerator of the ratio's logarithmic derivative is linear with nonzero slope). Its multiplicity therefore cannot reach q, and the factor (1−X)^d is a unit there.

If A,B are not both units but p≥7, first factor out their common p-power. If only one normalized channel is a unit, the bracket is a unit at X=1, so the pure content is simply the common exponent plus k. No mixed-clock assertion is made here for unequal channel valuations. If both normalized channels are units, the stated formulas apply after restoring the common p-power.

## Small physical tails

- At p=7 use the previously verified regular nine-vertex tail with A=3357, B=50004, δ=−1. On pure 49 and 343 clocks the first extra digits occur at depths **48 and 342**, respectively. The same tail followed by two singletons selects the other residue δ=−15/2, and its first-power d≡41 mod 42 gain does not lift.
- At p=17 four singleton vertices give B/A=16. This restores a physical higher gain at depth **288** on the 289-clock, without physically weighting the return arc. It is one depth later than the abstract six-weight seam.
- At p=19 nine singletons give B/A=512≡−1, first higher gain at **360** on the 361-clock. A single singleton selects the first-power branch that does not lift.
- In general whenever 2 has even order mod p, half that order's worth of singleton tail vertices gives δ=−1. If 2 has odd order this trick alone fails, but the regular-9 circulant with steps {1,2,3,4} has (A,B)=(3267,49608): appended by three singletons it selects 23, and without appending it selects 47. This is not a claim that every prime can be selected.

## Replay of common content

```js
function check(p,e,d,A,B){
 const q=p**e,b=q/p,phi=q-b,k=Math.max(0,Math.floor((d-b)/phi)),P=BigInt(p),M=P**BigInt(k+2);
 const z=()=>Array(q).fill(0n);
 const mul=(a,b)=>{const c=z();for(let i=0;i<q;i++)if(a[i])for(let j=0;j<q;j++)if(b[j]){let u=i+j;if(u>=q)u-=q;c[u]=(c[u]+a[i]*b[j])%M}return c};
 const pow=(a,n)=>{let b=z();b[0]=1n;while(n){if(n&1)b=mul(b,a);n>>=1;if(n)a=mul(a,a)}return b};
 const F=z(),G=z(),H=z();F[0]=1n;F[1]=-1n;G[1]=4n;H[0]=12n;H[1]=18n;
 const g=pow(G,d),h=pow(H,d),r=mul(pow(F,d),g.map((v,i)=>(BigInt(A)*v+BigInt(B)*h[(i+q-1)%q])%M));
 const extra=(d-k*phi===q-1&&(A+B)%p===0)||(e===1&&d-k*phi===q-2&&(15*A+2*B)%p===0&&(2*d-5)%p===0);
 const f=P**BigInt(k+Number(extra));
 if(r.some(x=>x%f)||r.every(x=>x%(P*f)===0n))throw Error([p,e,d,A,B,k,extra]);
 return extra;
}
let tests=0;
for(const [p,A,B] of [[7,3357,50004],[7,3357,4*50004],[17,1,1],[19,1,2],[17,1,16],[19,1,18],[11,1,10]])
for(let e=1;e<=2;e++){
 const q=p**e,phi=q-q/p;
 for(const d of new Set([1,2,Math.max(1,q-3),q-2,q-1,q,q+phi-2,q+phi-1,q+phi,79,107,41])){check(p,e,d,A,B);tests++}
}
for(const d of [341,342,341+294,342+294]){check(7,3,d,3357,50004);tests++}
console.log(tests);
```
