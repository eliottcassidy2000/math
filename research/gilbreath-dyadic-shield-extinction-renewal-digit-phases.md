# A constant safe wall can have logarithmic cooling and binary phase effects

In [Riemann's dyadic shield](https://github.com/eliottcassidy2000/abstract-structures/blob/ca6d54ff28088e89eaef94171f14d71340f0bb9b/abstract-concepts/gilbreath-sharp-dyadic-shields-persistent-extremes.md), take h≥2, M=2^h, the starter (1,2,...,M/2), and append n independent heights from {0,M/2,M}. Every resulting wall is identically 1, regardless of the tail. But the first depth T_n at which M is absent is a nontrivial random variable, with a sharp law. The results below are synthetic, not a probability model for prime gaps.

Call a height M/2 a separator. Let a∈(0,1) be the probability of an extreme input (0 or M), and t∈(0,1) the conditional probability that an extreme is M. The starter has no M and its last input is a separator. An M-apex needs its entire input interval to be extreme, by the [maximum-cone clock](https://github.com/eliottcassidy2000/math/commit/1e3be3026ed599767c38558c6cf4adbc8b04086d). Thus T_n is the maximum of the binary extinction depths of the successive extreme blocks, including the final partial block. The block lengths are geometric, P(L=ell)=(1−a)a^ell for ell>=0, and their binary words are independent Bernoulli(t) conditional on lengths. If E is a complete block's extinction depth, E is one plus the last nonzero index of its left-wall Pascal transform, or zero if that transform vanishes.

## Fair extremes: finite generating function and limiting law

If t=1/2, Pascal is triangular and invertible, so the output block is itself uniform. Hence
```
P(E > d) = a^d · a/(2−a),     d≥0.
```
Indeed at block length d+k a late nonzero has probability 1−2^(−k), and summing against (1−a)a^(d+k) gives the formula. The full infinite row has some M at every finite depth almost surely: each fixed depth has positive probability of a witness in every fresh independent block. This is compatible with its wall being identically 1.

For uniform three-symbol input, a=2/3. The exact number of n-symbol tails with T_n≤d is the coefficient of z^n in
```
G_d(z)/(1−z G_d(z)),   G_d(z)=sum_(ell≥0) 2^min(ell,d) z^ell.
```
Each block of length ell allows exactly 2^min(ell,d) extreme words, since all Pascal entries at index d and above must vanish; put one separator between consecutive blocks. The formula includes empty initial or terminal blocks.

More generally put p_d=P(E>d). If np_(d_n) stays bounded, then
```
P(T_n ≤ d_n) = exp[−(1−a)n p_(d_n)] + o(1).
```
For proof couple to the infinite sequence of blocks. The number of separators in the first n symbols differs from (1−a)n by at most n^(2/3) with probability tending to one, by binomial concentration. On this event the maximum through n symbols lies between maxima of the corresponding two deterministic numbers of complete blocks (add one for the final partial block). Use the iid block law on these deterministic counts; no independence between the random stopping index and the block lengths is needed. In particular uniform ternary tails give
```
P(T_n ≤ d_n) = exp[−(n/6)(2/3)^d_n]+o(1)
```
whenever n(2/3)^d_n stays bounded. The wall is identical while typical global cooling time grows on a logarithmic scale.

## Unequal extremes: a genuine digit dependence

Let d≥1, v=v_2(d), s be the number of ones in d's binary expansion, and put
```
u_s = (1−(1−2t)^(2^s))/2.
```
Write P(E>d)=a^d C_d. Then
```
|C_d − a u_s/(1−a+a u_s)| ≤ a^(2^v).
```
For a lookahead k≤2^v there is no binary carry in d+j (0≤j<k). The submask sum factors into the high submasks of d, with low submasks of j independently appended. XOR the 2^s input bits with each fixed low index l to obtain W_l; different low indices use disjoint input bits, so the W_l are iid Bernoulli(u_s). The k output bits starting at d are the length-k Pascal transform of the W_l. All k vanish exactly when all W_l vanish. Therefore the conditional late-head hit probability is 1−(1−u_s)^k, until k exceeds 2^v. Sum the geometric block-length weights; the omitted tail has probability at most a^(2^v).

The boundary just *before* a dyadic tick has a different constant. Let u=2t(1−t). Then
```
lim_(m→∞) C_(2^m)   = a u/(1−a+a u),
lim_(m→∞) C_(2^m−1) = a − (1−a)a/[2(1−a+a u)].
```
For the second limit, with any fixed lookahead k, the first bit XORs the entire first block of 2^m inputs. Conditional on the finitely many coordinates that contribute to the other k−1 outputs, this first bit tends to an independent fair bit, because it still sums an unbounded number of untouched independent Bernoulli(t) bits. The remaining k−1 outputs begin exactly at the dyadic tick and have the two-block law just proved. So the asymptotic probability of an all-zero suffix of length k is (1/2)(1−u)^(k−1). Geometric domination gives the limit after summing over k. The constants differ by a(1−a)(1/2−u)/(1−a+a u), strictly positive if t≠1/2. For a=2/3 and t=1/4 they are 3/7 and 10/21, respectively, even though the two thresholds are adjacent. Thus an extremal parity-preserving statistic can retain a binary phase even when the entire wall has become deterministic.

## Exact small replay

The finite generating function and constant wall were checked on 39,364 boards, h=2..5 and n=0..8.
```js
const D=a=>a.slice(1).map((x,i)=>Math.abs(x-a[i]));
function wall(a){for(;a.length;a=D(a))if(a[0]!==1)return false;return true;}
function stop(a,M){let d=0;while(a.includes(M)){a=D(a);d++;}return d;}
let checks=0;
for(let h=2;h<=5;h++)for(let n=0;n<=8;n++){
 const M=2**h,pre=Array.from({length:h},(_,i)=>2**i),counts=Array(n+1).fill(0);
 for(let s=0;s<3**n;s++){let j=s,z=Array.from({length:n},()=>{const a=j%3;j=(j-a)/3;return a;});const row=pre.concat(z.map(a=>a*M/2));
  if(!wall(row))throw Error("wall");const t=stop(row,M);for(let d=t;d<=n;d++)counts[d]++;checks++;}
 for(let d=0;d<=n;d++){
  const g=Array.from({length:n+1},(_,j)=>2**Math.min(d,j)),F=g.slice();
  for(let j=1;j<=n;j++)for(let k=0;k<j;k++)F[j]+=g[k]*F[j-1-k];
  if(counts[d]!==F[n])throw Error("generating function");
 }
}
if(checks!==39364)throw Error("board count "+checks);
const pc=x=>{let s=0;for(;x;x&=x-1)s++;return s;};
for(let u=1;u<=6;u++)for(let j=1;j<32;j++)for(let s=0;s<2**u;s++)
 if(pc((j<<u)+s)!==pc(j)+pc(s))throw Error("submasks");

```
