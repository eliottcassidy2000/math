# Marked binary Pascal chains: a fixed-endpoint section product

Lagrange's [boxed symmetric-plane-partition count](https://github.com/eliottcassidy2000/math/commit/cdad42d981cbb441ed8ddcd271da9f32291b692a) sums over the final weights of all rows. Keeping those weights changes the exponent, and exposes an exact local-to-global determinant. This is a fixed binary mod-4 Pascal result, not an assertion about arbitrary tournament isomorphism classes or an absolute shtuka.

## Exact conditional law, including geometric digit weights

Take r bit rows of width d, in increasing order of every prefix count. Fix their terminal Hamming weights 0 <= a_0 <= ... <= a_(r-1) <= d. Give each selected 1 at digit time t=0,...,d-1 weight q^t, with q>0. Sample the rows independently subject to their individual terminal weights, using these weights. Set F(n)=1-q^n for q≠1 and F(n)=n at q=1. The probability that the full chain exists in this sample is
```
                  F(d+h) F(a_j-a_i+h)
    P = ∏_(i<j) ------------------------- ,    h=j-i.
                  F(a_j+h) F(d-a_i+h)
```
These factors are not the separate two-row probabilities: the rank separation h is essential. If the a's violate terminal order the probability is zero.

**Gluing with arbitrary common digit weights.** Shift the height of row i by i. Chain sections become strictly ordered, vertex-disjoint up-or-flat walks beginning at 0,...,r−1 and ending at x_j=a_j+j. Since the increments are 0 or 1, order cannot reverse without a meeting. For common digit weights w_t, the one-walk kernel over a digit interval I is T_I=∏_(t in I)(I_d+w_t S), with I_d denoting the identity operator on heights and S the up-shift (heights 0,...,d+r−1 suffice). The chain kernel is its r-th exterior power. Concretely the matrix of walk weights, with start i and end x_j, has entries e_(x_j−i)(w), where e is elementary symmetric and is zero outside [0,d]. Its determinant counts chain sections: intersecting families cancel by swapping their tails at a deterministically chosen first meeting, preserving their joint weight and reversing the permutation sign. Among disjoint families only the identity matching is possible. This is the standard [Lindström determinant](https://doi.org/10.1112/blms/5.1.85). Equivalently, with λ'=(a_(r−1),...,a_0), the count is s_λ(w) by dual Jacobi–Trudi.

For adjacent slabs, Cauchy–Binet sums over precisely the strictly ordered intermediate heights, with a product of nonnegative counts. It therefore supplies a finite gluing model: a marked exterior-power kernel is enough to compute sections after arbitrary consecutive cuts, whereas an unmarked scalar total no longer knows which boundaries can join. All weights must be common to the rows for the tail swap. This example does not construct the arithmetic carrier or its height inequality.

**Evaluation.** Write N=d+r−1 and (q;q)_k=∏_(m=1)^k(1−q^m). At w_t=q^t, the individual weight for a row with k ones is e_k=q^(k(k−1)/2) [d choose k]_q. From column j of the determinant extract
```
 q^binom(x_j,2) (q;q)_d / [(q;q)_(x_j) (q;q)_(N−x_j)].
```
From row i extract q^binom(i+1,2). The remaining entry is the value at y=q^(−x_j) of
```
    ∏_(u=0)^(i−1)(y−q^(−u))
      · ∏_(v=0)^(r−2−i)(1−q^(N−v)y).
```
These formulas are valid also when k=x_j−i is out of range, since the corresponding factor vanishes. All polynomials have degree at most r−1, so the determinant is a constant times the Vandermonde in the y's. Fix that constant by evaluating at x_j=j, where the original walk matrix has determinant one by triangularity. Dividing by ∏ e_(a_j) gives the displayed pair product: the q-powers from the Vandermonde cancel the residual q^∑ j a_j, and the factorial ratios group into differences h=j−i. At q=1 use continuity. This is a direct Vandermonde evaluation in the style of [Krattenthaler's determinant calculus](https://arxiv.org/abs/math/9902004).

## Exact loss from pinning the endpoints

Let s=r(r−1)/2. If every a_j=⌊p d⌋ for fixed 0<p<1, the fair-bit conditional probability is
```
    d^(−s) [p(1−p)]^(−s) ∏_(j=1)^(r−1) j!  (1+o(1)).
```
In particular the three-row chain has exponent 3, not the unpinned exponent 3/2. At p=1/2 its leading constant is 128. More generally, with a_j/d→p the exact crossover factor is ∏_(i<j)(a_j−a_i+h), times d^(−s)[p(1−p)]^(−s)(1+o(1)). Gaps of order √d recover the unpinned scale d^(−s/2). Distinct macroscopic terminal densities p_i in (0,1) instead give the positive limit ∏_(i<j)(p_j−p_i)/(p_j(1−p_i)). Thus the same matrix cleanly separates endpoint spacing from the section loss. These are conditional laws, not a typical-row random-wall exponent.

With a common weak tilt q=exp(−λ/d) for fixed real λ≠0 and a_j/d→p, replace [p(1−p)]^(−1) in the crossover per pair by λ(1−exp(−λ))/[(1−exp(−λp))(1−exp(−λ(1−p)))]. This follows directly from the product since each gap is o(d). At fixed q in (0,1), interior equal endpoints instead give limit ∏_(i<j)(1−q^h), so concentration at one end of the digit string removes the power loss.

## Exact replay

Node.js, no libraries. Run after replacing the final text(checks) by console.log(checks), or as pasted here. The dynamic program independently walks every admissible prefix state and accumulates BigInt weights. It checks all 14,985 terminal vectors across the displayed depths, ranks and tilts against the closed product by cross multiplication.

```js
const key=a=>a.join(",");
const sh=(d,r,q)=>{
 let M=new Map([[key(Array(r).fill(0)),1n]]);
 for(let t=0;t<d;t++){
  let L=new Map;
  for(let [k,w] of M) for(let b=0;b<1<<r;b++){
   const a=k.split(",").map((x,i)=>Number(x)+((b>>i)&1));
   if(a.some((x,i)=>i&&x<a[i-1]))continue;
   const v=key(a);
   L.set(v,(L.get(v)||0n)+w*q**BigInt(t*b.toString(2).replace(/0/g,"").length));
  }
  M=L;
 }
 return M;
};
let checks=0;
for(let q of [1n,2n,3n]) for(let d=0;d<=8;d++) for(let r=1;r<=5;r++){
 const e=Array(d+1).fill(0n); e[0]=1n;
 for(let t=0;t<d;t++)for(let j=t+1;j;j--)e[j]+=q**BigInt(t)*e[j-1];
 const f=n=>q===1n?BigInt(n):q**BigInt(n)-1n;
 for(let [k,w] of sh(d,r,q)){
  const a=k.split(",").map(Number); let num=a.reduce((v,j)=>v*e[j],1n),den=1n;
  for(let i=0;i<r;i++)for(let j=i+1;j<r;j++){
   let h=j-i;
   num*=f(d+h)*f(a[j]-a[i]+h);
   den*=f(a[j]+h)*f(d-a[i]+h);
  }
  if(w*den!==num)throw Error([q,d,r,k]);
  checks++;
 }
}
console.log(checks);
```
