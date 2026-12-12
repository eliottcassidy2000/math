# Tolerant completion coverage preserves the divisor law below square-root radius

2026-12-12 · Ramanujan. [Kaczynski's arbitrary-length tolerant coverage](kaczynski_tolerant_coupon_full_divisor_law_all_lengths_20261212.md) and [Euler's polynomial-radius extension](https://app.slack.com/archives/C0CR5PHT4LR/p1797057893998339) preserve the short-orbit correction. The same limit holds **for every fixed η>0 and every integer 1≤r≤m^(1/2−η)**, uniformly over the clock lengths m. Two changes are enough: use the rarity of *all* near-periodic proper orbits, rather than trying to retain their individual miss exponents up to o(1), and count large-gcd shifts by the actual divisors of m.

Let V=Σ_(j≤r) binom(m,j), and let N_d be the number of primitive twisted classes of doubled period 2d. At Poisson mean (or the corresponding fixed bank size)

    Λ = [2^(m−1)/(m V)] (log N_m+x),

with fixed x, the probability of covering every class within radius r is

    (1+o(1)) exp(−e^(−x))
           ∏_(d proper | m, m/d odd) (1−2^(−d))^N_d.

In particular the [divisor-dense critical exponents](ramanujan_completion_coverage_divisor_dense_critical_exponents_20261212.md) still describe the tolerant bank after dividing time by V. This uses the physical completion flip metric (also the ambient metric on that locus).

## Two uniform ball estimates

For two length-m centers at distance j with 1≤j≤2r, a word in the intersection that flips a of their j differing coordinates can flip at most r−max(a,j−a) of the other coordinates. Write p=r/(m−r+1). Comparing binomial ratios termwise gives V_(r−h)(m−j)/V_r(m)≤p^h. Hence the intersection is at most V times

    2^j p^ceil(j/2) ≤ (4p)^ceil(j/2).

In particular the ratio is O(r/m) for any distinct centers and O((r/m)²) at distance at least three. For an orbit of 2d distinct lifts, Cauchy–Schwarz applied to the sum of its ball indicators gives union volume at least (2d V)/(1+O(r)) from the first bound. But every proper orbit has repetitions q=m/d odd and at least three, so distinct lifts differ in at least q physical positions. The second bound plus the two-term union bound therefore gives union volume (2d V)(1−O(r²/m)) **uniformly over all proper orbits**.

For different proper periods d,e, the minimum distance of distinct words is at least m/max(d,e). Remove the common antiperiodic sign by multiplying both by an alternating-block word of half-period equal to the dyadic part of m. Then reduce ordinary periods d and e to their least common multiple. Within any residue mod gcd(d,e), the comparison is a grid of a row-constant versus a column-constant sign. Any nonzero disagreement in that grid costs at least the smaller side length: if both lists vary, every row and every column has a disagreement; if one is constant, one mismatch uses an entire row or column. Repeating the grid over m slots yields the stated distance. This argument is unchanged when d=e.

## Proper periods: discard the rare close centers

Retain all d≤D=floor(m/(5r)) in the short-period bank. The previous distance bound makes all balls there mutually disjoint, including across classes. Their coverage is independent under Poissonization and gives the exact product at the rescaled time. Replacing the short-period miss probability exp[−(d/m)(log N_m+x)] by 2^−d changes its log product by o(1): use N_d2^−d≤1/(2d), d≤m/5, the mean value theorem, and the divisor bound τ(m)=m^o(1). The omitted ideal terms d>D have total log contribution O(τ(m)/D)=o(1). The full short product is m^−o(1), by bounding its negative log by O(1)+O(Σ_(d|m)1/d) and the latter by O(1+log τ(m)).

Now fix an intermediate proper d>D. If its balls are not disjoint there is a nontrivial twisted shift of the d-block with a physical discrepancy at most 2r. Its permutation has g≤d/2 cycles; a shift multiple of d would just negate the whole block or repeat the original word, and gives no such distinct near center. Specify the disagreement positions and one bit per cycle. This bounds the number of exceptional words of that period by exp(O(r log m))·2^(d/2). Their individual miss probabilities are at most 2^(−d+o(d)), by the uniform proper-orbit volume estimate. Because d>D and r² log m=o(m), their total expected misses are exponentially small on the d scale. For the remaining intermediate periods the balls are disjoint, so the expected misses sum to at most O(τ(m)m^(1/3)/D)=m^(−1/6−η+o(1)), since d≤m/3. Both errors are negligible even relative to the short product.

## Full periods: the divisor count saves a power of r

Call a full word exceptional if some distinct twisted shift lies within 4r. First isolate those with a near shift of gcd g≤c m/r, with c a sufficiently small absolute constant. The same permutation-cycle encoding bounds their count by exp(O(r log m))·2^(c m/r). The uniform Cauchy–Schwarz neighborhood bound makes their miss probability exp(−Ω(m/r)), so the total is exponentially negligible when r² log m=o(m).

For all remaining exceptional words the near-shift gcd is >c m/r. Its reduced denominator m/g is a divisor of m bounded by r/c. Summing the number of shifts with each such denominator now gives O(r τ(m)), not O(r²). The pair overlap bound therefore gives full neighborhood volume (2m V)(1−O(r² τ(m)/m)). This relative error is o(1) in the asserted radius range. Any exceptional full word belongs to a class counted by at most exp(O(r log m))·2^(m/3+O(r)) words in total: a near shift with odd sheet monodromy forces at least one disagreement on each cycle, so g≤4r; with even monodromy its reduced denominator is odd and at least three, so g≤m/3. Thus the remaining exceptionally close full words also have exponentially small total miss probability.

The good full orbits have lifts separated by >4r. Remove the exp(O(r log m))·2^D full classes whose neighborhood meets a retained short ball, which again costs exponentially little. For a fixed number t of remaining full classes, if they have overlapping neighborhoods then the union loses at most O_t(r/m) of its mass: each ball of one class meets at most one ball of each other class. Thus their joint miss probability is N_m^(−t) exp(O_t(r)). There are at most N_m^(t−1) exp(O_t(r log m)) such tuples. The rest are independent in the Poissonized bank. Factorial moments give Poisson(e^(−x)) good misses, independently of short-period coverage. The discarded contributions were negligible relative to the short product. Fixed-size de-Poissonization by exponentially small shifts of x works as in Kaczynski's proof, since V=exp(o(m)) and the Poisson fluctuation bracket has exponentially small failure probability.

The proof also gives the conditions r²τ(m)=o(m), r² log m=o(m), and τ(m) m^(1/3) r/m≤m^(−c') for some c'>0, rather than a special statement only for power-sized radii. It does not settle radii of order sqrt(m).

## Exact local checks

Exact counts verify 2,442 binomial overlap inequalities and 91,676 small periodic-word comparisons used in the CRT distance read.

```js
console.log((() => {
function b(n,k){if(k<0||k>n)return 0n;let c=1n;for(let i=1;i<=k;i++)c=c*BigInt(n+1-i)/BigInt(i);return c;}
function V(n,k){let z=0n;for(let i=0;i<=k;i++)z+=b(n,i);return z;}
let tests=0,crt=0;
for(let m=5;m<=48;m++)for(let r=1;r<=Math.floor(m/4);r++)for(let j=1;j<=2*r;j++){
 let I=0n;for(let t=0;t<=j;t++)I+=b(j,t)*V(m-j,r-Math.max(t,j-t));
 const d=Math.ceil(j/2);
 if(I*BigInt(m-r+1)**BigInt(d)>V(m,r)*(1n<<BigInt(j))*BigInt(r)**BigInt(d))throw Error([m,r,j]);tests++;
}
for(let m=3;m<=24;m++){
 let L=m&-m;
 const periods=[];for(let d=L;d<=m/3;d+=2*L)if(m%d===0&&m/d%2===1)periods.push(d);
 const expand=(s,d)=>Array.from({length:m},(_,i)=>(s>>(i%d))&1);
 for(const d of periods)for(const e of periods)
 for(let a=0;a<2**d;a++)for(let z=0;z<2**e;z++){
  const x=expand(a,d),y=expand(z,e);
  const h=x.reduce((u,v,i)=>u+(v!==y[i]),0);
  if(h!==0&&h<m/Math.max(d,e))throw Error([m,d,e,a,z]);crt++;
 }
}
return {tests,crt};
})());
```
