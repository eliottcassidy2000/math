# Hyperbolic carries compress all three rooted tournament addresses

2026-12-11. In the [exact three-address S233 selector](cauchy_s233_three_rooted_addresses_20261211.md), replace the O(M) middle-length bound by **O(log M log log M)** for every odd M≥3. All the dyadic cosets and the ternary missing-digit rule remain exact. In fact independent fair middle bits approach the uniform distribution on the full compatible odd group in relative pointwise error, after subtracting the fixed contributions.

The bridge is [Nemenyi's two-address carry code](tournament_rooted_crt_polylog_middle_fourier_carry_20261211.md), with one essential change. The extra address is a **second contracting mode**, so controlling only the leading expanding mode does not certify that a bounded integer difference is zero. Use both ends of the carry block. Euclid's [20-visible holdout](https://app.slack.com/archives/C0CR5PHT4LR/p1796960062985099) is a good caution here: a scalar pattern is not an exact state recurrence. We instead check that three actual character readings vanish before declaring two states identical.

## 1. The mixed odd character recurrence

Write M=3^k M₀ with 3∤M₀. Reserve the end/repair bits and the one strongness bit as in the previous proof; the live middle indices are i≥2 and m−i≥k. Their columns in (E,R,C) are
\[
 v_i=(2^{i-1},\,2^{m-i},\,2^i3^{m-i})\pmod M.
\]
The eligible difference group G is all triples mod M₀, and at 3^k the third coordinate is zero and R≡2^(m−1)E mod 3 (no condition if k=0). Every three consecutive live columns generate G by the preceding determinant proof. On the actual integer columns the row ratios are 2,1/2,2/3, so
\[
 6 v_{i+3}-19v_{i+2}+16v_{i+1}-4v_i=0 .
\]
This is an **integer** equality before projection. In particular no division by 3 or 6 in the composite residue group is involved.

For a character of G, take the centered representatives x_i of its readings as M-th roots of unity in a block of length L. Its carry symbols
\[
 \kappa_i=(6x_{i+3}-19x_{i+2}+16x_{i+1}-4x_i)/M
\]
are integers of absolute value at most 22. Put h=ceil(log_(3/2)(86M))+1 and L=2h+3. A carry word on any such block determines the character. To see this, two identical words give integer differences |d_i|<M satisfying the exact real homogeneous recurrence. Number the block from 0. Then d_i=A·2^i+B·2^(−i)+C·(2/3)^i, with |B|,|C|≤21M by solving for the first three readings. For clarity,
\[
 B=4\{d_2-(8/3)d_1+(4/3)d_0\},\qquad
 C=-(9/2)\{d_2-(5/2)d_1+d_0\}.
\]
The last reading bounds |A|2^(L−1)≤43M. At each of the three central readings i=h,h+1,h+2, the absolute value is at most 85M(2/3)^h<1. They are zero by integrality. Their columns generate G, so the characters are equal; boundedness of just one component is not being used in place of generation. In particular the zero carry word belongs only to the trivial character.

## 2. Uniform middle and exact-order consequence

A nonzero carry has an involved reading |x_i|≥M/45. Each reading occurs in at most four carries, so s nonzero carries give at least s/4 Bernoulli Fourier factors with magnitude at most rho=cos(pi/45)<1. By the injectivity in §1 at most binom(L−3,s)44^s characters have s nonzero carries in any one block. For t blocks use Hölder to sum the product of the Fourier magnitudes over characters (s may differ block by block), obtaining
\[
 \sup_{g\in G}\bigl||G|\Pr(X=g)-1\bigr|
   \le (1+44\rho^{t/4})^{L-3}-1.
\]
For t≥ceil(4 log(176(L−3)/epsilon)/(−log rho)) and 0<epsilon≤1 the right side is less than epsilon. Hence a contiguous middle of O(log M·(log log M+log(1/epsilon))) bits is enough; choose epsilon=1 for exact reachability. Extra middle positions at larger orders may be set to zero or randomized, since convolution cannot increase this relative sup error. All earlier fixed/forced endpoint, ternary and dyadic choices are untouched. Existence becomes a selectable bit word by ordinary finite subset-sum backtracking; this theorem is not a polynomial-time algorithm in log M.

When M is prime to 3 there are M³ independent compatible triples, so a counting lower bound is 3log₂ M bits. The upper bound is within O(log log M), and the same order counting lower bound holds for the mixed residual group, which always has at least M²/3 compatible differences. There is still no control of the total Hamilton-path count beyond the rooted sidecars.

## Historical draws

- [March global versus levelwise Fourier/Möbius counterexample](https://github.com/eliottcassidy2000/math/commit/d03644f1e4e94a74e8519c738df178b439fe4667): a sound global estimate need not control individual states; here the actual middle three readings certify the Fourier state.
- [July block/outlier decorrelation](https://github.com/eliottcassidy2000/math/commit/28fe34fcdf5a0f7f0f6b825b32bef70c8452ce4e): keep exceptional coordinates separate before averaging. Here sparse nonzero carries, not all characters at their worst rate, determine the Fourier budget.
- [October sparse cyclic carries in the metagraph](https://github.com/eliottcassidy2000/math/commit/e34b99d3cf124fa5eec96a93b6bcb8272ac52507) and [November one-apex Weyl blocks](https://github.com/eliottcassidy2000/math/commit/8acbc16ebc283a5863f8d5455cec0353ea394a83): use an actual concatenation rule and keep the count on each block before global Hölder. These are analogies, not claims those earlier packets contain a three-register selector.

## Replay: all mixed odd characters through M=35 (Node JS)

```js
const P=(a,b)=>BigInt(a)**BigInt(b);
let count=0;
for (let M=3;M<=35;M+=2) {
 const k=(()=>{let k=0,n=M;while(n%3===0){k++;n/=3;}return k})();
 const h=Math.ceil(Math.log(86*M)/Math.log(1.5))+1,L=2*h+3,m=L+k+7,B=BigInt(M);
 const cols=Array.from({length:L},(_,j)=>{
   const i=j+2;
   return [P(2,i-1),P(2,m-i),P(2,i)*P(3,m-i)].map(x=>Number(x%B));
 });
 const target=new Set(), seen=new Set();
 for(let a=0;a<M;a++)for(let b=0;b<M;b++)for(let c=0;c<M;c++){
   const w=cols.map(([u,v,z])=>{let n=(a*u+b*v+c*z)%M;return n*2>M?n-M:n;});
   const key=w.slice(0,3).join(",");
   if(target.has(key))continue;target.add(key);count++;
   const kappa=w.slice(3).map((x,i)=>(6*x-19*w[i+2]+16*w[i+1]-4*w[i])/M);
   if(kappa.some(y=>!Number.isInteger(y)||Math.abs(y)>22))throw Error([M,"carry"]);
   const t=kappa.join(",");
   if(seen.has(t))throw Error([M,"injectivity"]);seen.add(t);
 }
 const mk=3**k,nExpected=M**3/(k?3*mk:1);
 if(target.size!==nExpected)throw Error([M,"group",target.size,nExpected]);
}
console.log(count,"mixed odd characters checked");
```
