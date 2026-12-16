# The 7–21–63 ladder has a quadratic square-edge spacing law

Let H_j=7·3^j and (a_j,b_j)=((H_j−1)/2,(H_j+1)/2). This is the common coordinate of (3,4), (10,11), (31,32). There are three different operations on it. Formal signed Collatz growth gives a_(j+1)=3a_j+1 and b_(j+1)=3b_j−1, before any halving and without asserting that those are legal moves at every rung. In the square-sum graph a genuine edge needs a square root of the *actual* sum. In the tournament spectrum, tripling is realized by an ordinal sum with a directed triangle, once a tournament exists. Only the numerical recurrence carries between all three.

## Square-sum graph on the whole ladder

All lower–lower sums are 6 mod 7. A mixed sum within a rung is H_j and has 7-adic order one. Across rungs the mixed sum at lag d>0 is 7·3^i(1+3^d)/2, where i is the earlier rung. Its 3-adic unit is 2 mod 3, so it is never a square, regardless of the valuation parity. An upper entry on an odd rung is 3 mod 4, while an upper entry on an even rung is 0 mod 4. Thus the only possible edges are between upper entries of even rungs. Write
```
B_i=b_(2i)=(7·9^i+1)/2.
```
The edge B₀=4 to B₁=32 is genuine (sum 36). It is the **only** edge at 4 on the entire ladder: for j≥1, B₀+B_j=9B_(j−1), and for j>1 the factor B_(j−1) is 2 mod 3.

**Quadratic spacing theorem.** Suppose 4≤i<j and B_i+B_j is a square. Put u=9^i and let m_i be the largest integer m≥1 with 4·28^(m−1)≤u. Then
```
j ≥ ceil(2i m_i − (m_i−1) log₃ 8 − log₃(2√8)).
```
In particular every possible later neighbor has j≥(2 log₂₈ 9)i²−O(i), with leading constant about 1.3188. Index i here counts even rungs. This rules out every fixed-width band and every bounded ratio of the two indices for sufficiently large i. This does not exclude extremely distant square edges. The first 450 upper even entries give exactly one edge by an independent finite check.

### Proof of the spacing law

If s²=B_i+B_j, then s²=1+(7/2)(9^i+9^j). Modulo u this gives s≡±1. In particular s≥u−1. If j≤2i−1 then
```
s² ≤ 1+(7/2)(u+u²/9) < (u−1)²
```
for u>9: the difference of the two sides is (11/18)u(u−9). Thus j≥2i.

Take m≥2 with j≥mi. The last term 9^j vanishes mod u^m, so modulo u^m the positive integer s must be one of the two roots given by the truncated binomial series R_m(u)=Σ_(k<m)c_k u^k, where c_k=binom(1/2,k)(7/2)^k. The two-root conclusion holds because R_m≡1 mod 3, and s−R_m and s+R_m cannot both be divisible by 3. All coefficients are dyadic, by the Catalan identity for the binomial coefficient. The exact denominator exponent is 2k+v₂(k!) for k≥1: the product of the odd numerator factors has no factor of 2. These exponents strictly increase.

Let Q_m be the last (and largest) reduced denominator and P_m=Q_m R_m; Q_m≤8^(m−1). Because u is odd, the top term of P_m(u) is odd and all earlier terms are even. Therefore Q_m s≡±P_m(u) mod u^m cannot give literal equality: its two sides have opposite parity. The integer multiple of u^m separating them is nonzero. By |c_k|≤(7/2)^k,
```
|P_m(u)| < 2·28^(m−1) u^(m−1) ≤ u^m/2
```
whenever m≤m_i. Consequently s≥u^m/(2·8^(m−1)). Comparing with s≤√8·3^j gives the displayed inequality with m in place of m_i. It also gives j>2mi−4(m−1), since 2√8·8^(m−1)<3^(4(m−1)) for m≥2. For i≥4 this last lower bound is at least (m+1)i. Starting at m=2 we can therefore iterate all the way to m_i. The essential mark is the nonintegral dyadic coefficient of the square root; keeping just the 3-adic congruence without that coefficient would not force the nonzero carry.

## What Zsigmondy and Chan–Pak see

The mixed square-sum chord has a normalized odd-prime factor (3^d+1)/2, after dividing out 7·3^i. For every d≥2, [Bang–Zsigmondy](https://www.kurims.kyoto-u.ac.jp/~kyodo/kokyuroku/contents/pdf/0998-3.pdf#page=2) applied to 3^(2d)−1 supplies a prime of order exactly 2d for 3. It divides 3^d+1 but none of the earlier normalized lag factors. For d=1, 3²−1=8 gives the exception. The first such lag prime is 5 at d=2, then 7 at d=3: 3³+1=28. Seven is not new on the **raw** ladder, where it already divides every mixed sum. The theorem guarantees a new order, not an odd valuation and not a square obstruction by itself. The square obstruction here comes from the modulo-three unit; the quadratic gap comes from exact square-root carry. The [archived rank-three-unit treatment of 8^r+9^r chords](https://github.com/eliottcassidy2000/math/blob/165e7bc374614cdd675373015a6966eff1cd23a3/research/ramanujan-collatz-off-row-raw-square-chords-one-dyadic-level.md) uses a different squareclass normalization and does not by itself prove this fixed-label spacing law.

**The two Zsigmondy clocks split at the third entry.** The March archive records the exact equalities 7=Φ₃(2) and 21=Φ₃(4). They extend to the multiplicative divisibility chain J_m=Φ₃(2^(2^m)), not to H_m. Cyclotomic factorization gives
```
J_m = ∏_(0≤r≤m) Φ_(3·2^r)(2) = 7, 21, 273, 65793, … .
```
For m=1 the new factor is Φ₆(2)=3, which has order 2 for base 2, **not** order 6. This is exactly the exceptional exponent six in Bang–Zsigmondy for base 2. At m=2 the next factor is Φ₁₂(2)=13, with order 12 for base 2, so 273, not 63, is the next cyclotomic reading. At every m≥2 the cyclotomic clock acquires a primitive divisor of 2^(3·2^m)−1, whereas the centered Collatz and ordinal-sum tournament clock can only add powers of 3. This identifies why the two histories agree twice and then separate, not just a numerical mismatch.

For the [Chan–Pak discussion, Conjecture 6.2](https://www.math.ucla.edu/~pak/papers/DominoPermanent16.pdf#page=17), 7 and 21 are the conjectural exclusions. **63 is not an exclusion.** The [March archive census](https://github.com/eliottcassidy2000/math/blob/a9831ef8ef307c279690cdde8ddc66fb1b37db9b/05-knowledge/results/moat_n8_analysis.out) already found it at eight vertices, and the replay verifies one explicit adjacency matrix. Appending an ordinal-sum directed triangle multiplies the path count by three: there are no backward inter-block arcs, so a Hamilton path is a concatenation of two Hamilton paths. This constructs all H_j for j≥2 at orders 8+3(j−2). It does not settle nonexistence of counts 7 or 21. The historical [H=21 entry](https://github.com/eliottcassidy2000/math/blob/ce0e170358a2ea911550ad1415c51d29c3fee958/01-canon/theorems/THM-075-h21-permanent-gap.md) explicitly marks that question as conjectural, despite the filename. The older [chain-prime/Cassini drawings](https://github.com/eliottcassidy2000/math/blob/88e4d6d8a1ee984a27973d9e6129f6b9e7a65214/05-knowledge/results/cassini_deep_s116l.out) likewise warn that adjacent products and genuine square contacts are distinct observables.

## Exact replay

```js
const assert = require("node:assert/strict");
const witness = ["00101100","10111110","00001100","10101111",
                 "00000101","00000001","10101101","11100000"];
const N=8, dp=Array.from({length:1<<N},()=>Array(N).fill(0));
for(let a=0;a<N;a++){
 assert.equal(witness[a][a],"0");
 for(let b=a+1;b<N;b++)assert.notEqual(witness[a][b],witness[b][a]);
 dp[1<<a][a]=1;
}
for(let s=1;s<(1<<N);s++)for(let a=0;a<N;a++) if(dp[s][a])
 for(let b=0;b<N;b++) if(!(s>>b&1)&&witness[a][b]==="1")
  dp[s|(1<<b)][b]+=dp[s][a];
assert.equal(dp.at(-1).reduce((a,b)=>a+b,0),63);
function sqrt(n){
 let v=1n<<BigInt(Math.ceil(n.toString(2).length/2));
 for(;;){const w=(v+n/v)/2n;if(w>=v)return v;v=w;}
}
let b=4n, B=[]; for(let i=0;i<450;i++,b=9n*b-4n)B.push(b);
const hits=[];
for(let j=0;j<B.length;j++)for(let i=0;i<j;i++){
 const sum=B[i]+B[j],s=sqrt(sum);
 if(s*s===sum)hits.push([i,j,String(s)]);
}
assert.deepEqual(hits,[[0,1,"6"]]);
console.log({paths:63,pairs:450*449/2,hits});
```
