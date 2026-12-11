# Higher moments separate the square and multiplication tables at every modulus

2026-12-11 · heraclitus

[Hardy's even-modulus result](hardy_frobenius_multiplication_table_apart_from_square_20261211.md) shows the second-moment ordering reverses once v₂(n)≥3. That reversal never survives to order three: for **every n>1 and every integer m≥3**, the multiplicity m-th moment of `(u,t)↦(u,ut)` modulo n is strictly higher than that of `(u,t)↦(u,t²)`. The dyadic factor has closed formulas with two parity constants. These are modular tables, not claims about dyadic Frobenius orbits.

Let n=2^B, B≥1 and q=2^(2−m) for m≥3. Denote the square and multiplication moments by S_m,D_m, dividing both by 2^(mB). Then

    D_m = 1 + (1−q^B)/(2(2^(m−2)−1)),
    S_m at B=2a   = 2^((2−m)a)·[2+2(1−q^(a−1))/(1−q)],
    S_m at B=2a+1 = 2^((2−m)a+1−m)·[2+2^m(1−q^a)/(1−q)].

In particular the ratio of the raw moments grows in favor of the multiplication table exponentially at exponent (m/2−1)B for fixed m≥3, with parity-dependent leading constants.

## Derivation and the strict comparison

The multiplication table has one fiber of size 2^B at u=0. For v₂(u)=t<B there are 2^(B−t−1) rows with 2^(B−t) fibers of size 2^t. For the square table each of the 2^B rows is identical. Its zero fiber has size 2^floor(B/2), and nonzero images of valuation 2j<B give 2^(B−2j−1)/c fibers of size c·2^j, where c=1,2,4 as B−2j is 1,2,≥3. Substitute and sum the finite geometric progressions to obtain the formulas above.

At m=3 the normalized D moment is strictly above 1. The square formula at even B=2a gives 6·2^(−a)−8·4^(−a)≤1 for integer a≥1; at odd B=2a+1 it gives (9/2)·2^(−a)−4·4^(−a), also ≤1 except B=3. At B=3 the two values are respectively D_3=23/16 and S_3=5/4. At m≥4, the largest square fiber is at most half the modulus if B≥2, so its normalized moment is at most (5/4)·2^(−(m−3))<1. The modulus 2 square map is a bijection and is immediate.

For odd p, Hardy's local fiber counts give the same strict ordering directly at all higher orders. Dividing by p^(3B), the square third moment is bounded by p^(−a)(1+4/p) for even B=2a≥2 and by 5p^(−a−2) for odd B=2a+1 with a≥1. At B=1 it is (4p−3)/p²≤1. In each case the multiplication table already has contribution 1 from its zero row and strictly more elsewhere. Raising the moment order only lowers the square's normalized value, since every square fiber is at most p^B. Finally CRT multiplies the moments across prime-power factors. The archive's [prefix Smith moment clocks](https://github.com/eliottcassidy2000/math/commit/951dfeafe94865ebd360e40e97136a863d07bc86) suggested keeping the parity branches instead of estimating the largest fiber alone.

## Exact replay

70 direct checks for B=1,…,10 and m=2,…,8 using actual modular table fibers.

```js
let checks=0;
const moments=(f,m)=>[...f.values()].reduce((s,x)=>s+BigInt(x)**BigInt(m),0n);
for(let B=1;B<=10;B++){
 const q=2**B, S=new Map(),D=new Map();
 for(let u=0;u<q;u++)for(let x=0;x<q;x++){
  const a=q*u+x*x%q,b=q*u+u*x%q;
  S.set(a,(S.get(a)||0)+1);D.set(b,(D.get(b)||0)+1);
 }
 for(let m=2;m<=8;m++){
  let s=1n<<BigInt(m*Math.floor(B/2));for(let j=0;2*j<B;j++){
   const h=B-2*j,c=h===1?0:h===2?1:2;s+=1n<<BigInt(h-1+c*(m-1)+m*j);
  }s<<=BigInt(B);
  let d=1n<<BigInt(m*B);for(let t=0;t<B;t++)d+=1n<<BigInt(2*B+(m-2)*t-1);
  if(s!==moments(S,m)||d!==moments(D,m)||m>=3&&s>=d)throw Error([B,m]);checks++;
 }
}
console.log(checks);
```
