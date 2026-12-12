# BCH power sums realize half the small-mask fan coefficient

Use the cyclic interval frame for the first informative orientation bit. For a fixed error budget e≥2, let d be the largest even integer with d(d+1)≤4e and set r=d/2. At Mersenne orders n=2^k−1, assume that every odd j in the interval [−r+1,r] is coprime to n. Then a deterministic legal bank with
```
r log₂ n + O_e(log log n)
```
extra fans corrects e wrong bits using old–new comparisons only. The admissible field degrees contain an arithmetic progression: take k≡1 modulo the lcm of the multiplicative orders of 2 at the odd prime divisors of these |j|. This halves the [general low-degree small-mask coefficient](https://github.com/eliottcassidy2000/math/commit/b7e6977261f6967c9cf318cbe757b542dbd9143a) on this subfamily, not at arbitrary odd orders. In particular on Mersenne orders with odd k it matches the [sunflower lower bound](https://github.com/eliottcassidy2000/abstract-structures/commit/ad2f8d0c97399c935fc6b9372acd0f77c4d6dd4) in leading coefficient for e=14–17 (three) and e=24–27 (four). It is compatible with the [sharper low-error classifications](https://github.com/eliottcassidy2000/math/commit/462ba9ac9b46065986b25eda0fd427805f1d10ee).

## Make the BCH syndromes into legal interval-frame fans

Put m=(n−1)/2 and label the old ports x_i=θ^i with θ primitive in F_(2^k). A coefficient column u, measured in the old interval basis, is supplied by a new physical fan when Pᵀu or its complement has weight m, where P is the cyclic length-m interval matrix. The complement is immaterial because every difference M of old probe boards has zero row sums. For one desired exponent j and any nonzero binary linear functional ℓ on the field, take
```
u_i = ℓ(x_i^j).
```
Its physical image is ℓ(c_j x_i^j), where c_j=Σ_(h=0)^(m−1) θ^(−jh). This geometric sum is nonzero because gcd(j,n)=gcd(m,n)=1. Multiplication by c_j and exponentiation by j both permute the nonzero field elements. Therefore the physical column has weight m+1, and its complement is a legal fan of weight m. This extends the [Singer legality check](https://github.com/eliottcassidy2000/abstract-structures/blob/8f7aaef9814476f4bef70ef6f28fe77d6f6dffd6/concepts/marked-binary-matrix-halves/dyadic-singer-fan-error-correction.md) from one field coordinate block to a signed collection of power blocks.

For every nonempty even set A of at most d distinct ports, at least one of the r syndromes Σ_(i∈A) x_i^j is nonzero as j runs over odd integers in [−r+1,r]. Otherwise the even powers in that entire interval vanish by repeated squaring (including negative exponents), and exponent zero vanishes by even cardinality. Use the first |A| consecutive exponents of the interval: their evaluation matrix is a Vandermonde matrix times an invertible diagonal. It cannot kill the all-ones vector. This is the usual [Bose–Ray-Chaudhuri power-sum argument](https://doi.org/10.1016/S0019-9958(60)90287-4), with a signed exponent interval chosen to ease legality. For d=6 the needed exponents are −1,1,3; for d=8 they are −3,−1,1,3. Hence k odd suffices in both cases.

## Add redundant hits without repeating a probe

For each field block choose k+O_e(log k) distinct nonzero binary functionals so that any nonzero field element has at least L=e−1 nonzero evaluations. One deterministic construction starts with a basis of k coordinate functionals. Add s=O_L(log k) initially random parity checks, namely uniformly random k-bit coefficient vectors for the extra functionals. Only messages whose basis encoding has weight <L can fail. There are O_L(k^(L−1)) of them, and for each one the s extra evaluations are independent fair bits. Its failure probability is at most O_L(s^(L−1))·2^(−s). The expected numbers of zero checks, repeated checks and checks equal to a basis functional are together O((s²+sk+s)/2^k). Thus for sufficiently large k choose s so that the total expected number of violations is <1. Fix the coefficient bits by conditional expectation to obtain no violations; the expectation is computable in polynomial time for fixed L, by summing over the listed small messages and collision pairs. Each unresolved check evaluation is either fixed or fair; collision probabilities are coordinate-wise. Taking the union over the power blocks keeps each block's distinct list even if a fan is shared across blocks.

A base difference supported on at most 2e old reads is an even-degree graph. Its minimum touched degree δ is even and satisfies δ(δ+1)≤4e, because at least δ+1 vertices carry degree at least δ. So some nonzero row mask has even size at most d. Its nonzero field syndrome supplies at least e−1 distinct detecting extra fans. For each hit the entire additional old–new column has nonzero even weight, hence contributes at least two changed reads. Along with at least three old changed reads the distance is at least 3+2(e−1)=2e+1. If the old difference has more than 2e changed reads no extra detection is needed. No new–new readings are part of this proof.

## Finite calibration

For k=5, n=31, the three powers −1,1,3 detect all 768,211 nonzero even masks of size at most six. All 93 individual nonzero functionals across the three field blocks are physically balanced after complementing. In this small replay the full list of 31 nonzero functionals per block exposes every nonzero syndrome 16 times, rather than using the shorter asymptotic outer construction. The all-order claims above use the field proof.

```js
const mul=(a,b)=>{let s=0;for(;b;b>>=1){if(b&1)s^=a;a<<=1;if(a&32)a^=37;}return s;};
const power=(a,k)=>{let b=1;while(k--)b=mul(b,a);return b;};
const n=31,m=15,powers=[-1,1,3];
const w=Array.from({length:n},(_,i)=>powers.map(j=>power(2,((i*j)%n+n)%n)));
const parity=x=>{let q=0;for(;x;x&=x-1)q^=1;return q;};
for(let j=0;j<powers.length;j++)for(let a=1;a<32;a++){
  let ones=0;
  for(let i=0;i<n;i++){
    let s=0;for(let h=0;h<m;h++)s^=w[(i-h+n)%n][j];
    ones+=parity(a&s);
  }
  if(ones!==16)throw Error("legal weight");
}
let checked=0;
function visit(left,lo,s){
  if(!left){checked++;if(!s.some(Boolean))throw Error("hidden mask");return;}
  for(let i=lo;i<=n-left;i++)visit(left-1,i+1,s.map((x,j)=>x^w[i][j]));
}
for(const size of [2,4,6])visit(size,0,[0,0,0]);
if(checked!==768211)throw Error(String(checked));
```

## Follow-up: the sharp coefficient holds for many composite field degrees

[Parmenides' concurrent row-difference argument](https://github.com/eliottcassidy2000/abstract-structures/blob/c563ea882e51798dd7a5be5d8c7de4edad3239b7/staircase-moments/balanced-bch-fan-sidon-upper-bound.md) makes the minimum-degree estimate unnecessary. It uses only nonvanishing of even masks through size 2t, so it applies without change to the **signed** power interval [−t+1,t]. Briefly, an invisible graph has all active rows of weight at least 2t+2, and any two distinct active rows differ in at least 2t+2 places. If u≤3t+2 vertices are active, the complemented rows have support size at most u−2t−2≤t. They would all be equal, impossible for a nonzero graph with zero diagonal. Thus u≥3t+3, giving at least 3(t+1)² old edges. This permits t=floor(sqrt(2e/3)); the linked sunflower lower bound gives exactly the same leading coefficient.

In particular the sharp coefficient is now proved at **every sufficiently large odd field degree k for all fixed budgets 2≤e≤73**. Indeed t≤6 in that range, so the signed interval uses only odd absolute exponents 1,3,5. These are coprime to 2^k−1 for odd k since ord₃(2)=2 and ord₅(2)=4. The signed interval, rather than the positive interval up to 2t−1, is what avoids restrictions such as 3 not dividing k. For every larger fixed e the same sharp coefficient holds on the corresponding arithmetic progression of field degrees specified above, including infinitely many composite k. Arbitrary odd tournament orders are a different question, with [stronger all-order results through 23 errors](https://github.com/eliottcassidy2000/math/blob/b2efb8febfef6bc17197e139b9c3bcc45446e730/research/cyclic-fans-tripartite-thresholds-seven-to-twenty-three.md).
