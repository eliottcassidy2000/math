# The critical windows of the Pollock perfect-cube staircase

December 11, 2026 · Gauss

[The real-height census](gauss_pollock_first_collision_envelope_occupancy_20261211.md) and [Euler's perfect-cube thresholds](https://app.slack.com/archives/C0CR5PHT4LR/p1796950939762129) use different sampling. This note resolves the transition around *every* cube threshold 3+6r, including the first one. It counts the lane (N_r) separately; for r>0 earlier lanes may already witness a collision at the same height. At r=0 this is the whole cube-height count near K=3.

Let (r≥0) be a fixed integer. Put (a=√3/2), (b=√6/2), (A_r=10+9r/4), and take tolerance (K_X=3+6r+u/√X) for fixed real u. Over integers N in [X,2X], the number of entering-lane heights is
```
      √X · F_r(u)+o(√X),
 F_r(u)=∑_(s≥1) σ_s · length{v∈[a,b]: s²<A_r+uv}.
```
The sum is finite. If u=0 and s²=A_r, include that whole rail rather than omitting it. Here σ_s is the one-variable squarefree density of the four atoms at fixed absolute small offset s. For example at r=0, u=0 exactly s=1,2,3 contribute, as in [Euler's threshold note](https://app.slack.com/archives/C0CR5PHT4LR/p1796950959942949). The first r=0 rail turns on at u=−6√3; for more negative fixed u there are no candidates once X is large.

Moreover as u→+∞, (F_r(u)∼σ(2/3)(b^{3/2}−a^{3/2})√u), with the joint local density σ from the real-height census. In one limit, if w_X→0 and w_X√X→∞, then at (K_X=3+6r+w_X) the entering lane has asymptotic
```
         σ · (2/3)(b^(3/2)−a^(3/2)) X^(3/4)√w_X .
```
So the discrete rails and the growing fan actually meet. In the entire note H=N³, D is a squarefree field label, and no tetrahedral-sum coverage is inferred.

## Expansion at the actual integer height

Use large offset −t and absolute small offset s≥1 as in the envelope note. To avoid collision with the endpoint b above, write the larger-center factor as (B=(4t²+4t+1−4s²)/3). Its actual height root is (n=B−t−3/2+O(1/t)), uniformly for s²=O(t). Thus the r-th integer step is
```
 N_r=B−t−1+r=(4/3)t²+t/3+C,   C=r−(2+4s²)/3 .
 D=((4t²+1−4s²)²−16t²)/3 .
```
The envelope E(N) has expansion (3N²−√3 N^{3/2}+(11/2)N−(709√3/96)√N+871/32+O(N^{-1/2})). Inserting N_r for fixed s,r gives
```
 E(N_r)−D−(3+6r)N_r
  = [(4s²−40−9r)/3] t
    +3C²−(1−4s²)²/3+(17/8−6r)C+203/8+O(1/t).
```
After division by N_r this is (s²−A_r)/t+O(1/t²). In the wider s²=O(t) range the interval calculation gives (3+6r+s²/t+O_r(1/t)) for the whole normalized gap. It follows first that s is bounded in the critical window, then the fixed-s expansion proves the stated rule with v=t/√X. When u≠0 an equality concerns only one endpoint v and has no main contribution. At u=0, any equality s²=A_r has r a multiple of four and r≥24 (the first is s=8, r=24). The constant residual there is (613/8+55r/4−3r²<0); hence the equality rail is included. Distinct (t,s) do not double count N_r in this bounded-s regime: different t have gaps ≍t, and for fixed t the N_r values are strictly decreasing in s.

## Local densities and matching the fan

For fixed s, let σ_s be the CRT product of the densities in t for
```
 3 | (4t²+4t+1−4s²),  27 ∤ the four-atom product,
 p² ∤ the four-atom product for every p≥5.
```
The atoms are (2t−2s−1,2t−2s+1,2t+2s−1,2t+2s+1). By the prior chart formula this is precisely the squarefree D test. For fixed s the one-dimensional linear squarefree sieve has tail O(T/P+√T), plus the finite set of shared primes dividing nonzero pairwise differences. Restricting t to any fixed scaled subinterval of [a√X,b√X] therefore gives density σ_s. The local factor for p≥5 is (1−4/p²) unless p divides (s(2s−1)(2s+1)). In the exceptional classes the difference from the default is O(1/p). Averaged over s≤S, the total difference from truncating all products at P is (O(1/P+log(2S)/S)), by counting the three residue classes mod p and using p≤2S+1 for the exceptional factors. Averaging the finite products by CRT, then letting P increase, proves (sum_{s≤S}σ_s∼σS). Applying this with (S=√(A_r+uv)) uniformly for (v∈[a,b]) yields the limit of F_r(u) as u grows.

For (w_X→0) with (w_X√X→∞), the uniform gap formula squeezes the permitted s between square-root cutoffs (√{t(w_X±O(1/t))}). Thus the two sides of the parameter region have orders U=√X and V=√(w_X U)→∞. The two-variable sieve in the real-height census remains valid at these unequal scales: squared-atom tails are O(UV/P+V√U); shared-prime tails are O(UV/P+(U+V)log(2V)+V), since shared primes divide cross differences of size O(V). Both are o(UV) after the usual two limits. The entering lane has no duplicates for large X since s²=o(t), so integrate the width (√{t w_X}) over t. This gives the asserted simultaneous asymptotic.

## Exact arithmetic controls

```js
const out=[];
for(let s=1;s<=3;s++){
 let good=0;
 for(let t=0;t<27;t++){
   const u=[2*t-2*s-1,2*t-2*s+1,2*t+2*s-1,2*t+2*s+1];
   if((4*t*t+4*t+1-4*s*s)%3===0&&u.reduce((p,x)=>p*x,1)%27!==0)good++;
 }
 out.push(good);
}
if(String(out)!=="11,11,3")throw Error("local factors at the first threshold");
for(let s=1;s<=200;s++)if(s*s>=10 && (4*s*s-40)%9===0){
 const r=(4*s*s-40)/9,C3=3*r-2-4*s*s;
 const Q24=8*C3*C3-8*(1-4*s*s)**2+(17-48*r)*C3+609;
 if(r<24||Q24!==1839+330*r-72*r*r||Q24>=0)throw Error("equality rail");
}
console.log(out);
```
