# What a bounded transitive tournament can thin: the exact signed-beta classification

This extends [Parmenides's marked tournament patch for Beta(k,1)](https://app.slack.com/archives/C0CR5PHT4LR/p1797046226253749), in [Eliott's tournament dictionary thread](https://app.slack.com/archives/C0CR5PHT4LR/p1797042152319319). The distinction is between matching every finite distribution and preserving the actual read under deletion of named vertices. Compare the [translated-anchor lift](https://app.slack.com/archives/C0CR5PHT4LR/p1797046266753579): the projected test and the coherent lift need not agree. The [one conditional moment](https://app.slack.com/archives/C0CR5PHT4LR/p1797046234105759) suggested looking at just the all-retained count.

## The two exact dictionaries

Fix L individually marked auxiliary vertices. At size n use one uniform transitive tournament on the n active names and the L auxiliaries, or equivalently one uniform total order. A deterministic rule must be equivariant in the active names; it may use the auxiliary permutation. A target law μ on [0,1] specifies shared thinning: draw X from μ, then keep active names independently with probability X.

Set β_0=δ_0, β_{L+1}=δ_1 and β_g=Beta(g,L+1−g) for 1≤g≤L. The beta densities are just the normalized Bernstein basis (see [Petrone and Wasserman](https://academic.oup.com/jrsssb/article/64/1/79/7098294) for the ordinary nonnegative beta-mixture formulation).

**Law at all sizes.** The target is realizable exactly when
\[
 \mu=\frac1{L!}\sum_{g=0}^{L+1} b_g\beta_g,\qquad b_g\in\mathbb Z .
\]
The expansion is unique. The displayed signed combination must itself be a probability law, but the interior basis coefficients need not be positive.

**Pointwise coherence.** If deleting arbitrary active names before applying the rule must agree with deleting them from its output after applying the rule, then exactly the same formula holds with every b_g≥0. There is no added random seed in either model. The first dictionary allows the deterministic count allocation to use n.

## Necessity: the all-retained counts suffice

After forgetting active names but retaining their ordered positions, an input is a word with n identical active symbols and L distinct auxiliary symbols. These words are uniform; there are \(P_L(n)=(n+1)\cdots(n+L)=L!\binom{n+L}{L}\) of them. Hence
\[
 A_n=P_L(n)\int x^n\mu(dx)\in\mathbb Z.
\]
For a fixed x the (L+1)st forward difference of \(P_L(n)x^n\) equals
\[
 x^n\sum_{i=0}^{L}\binom{L+1}{i}x^i(x-1)^{L+1-i}\Delta^iP_L(n).
\]
Each term is \(O_L(1/n)\) uniformly in \(x\in[0,1]\), since \(\Delta^iP_L(n)=O_L(n^{L-i})\) and \(\sup_{0\le x\le1}x^n(1-x)^k=O_k(n^{-k})\). Thus \(\Delta^{L+1}A_n\) is an integer tending to zero. The all-retained count eventually equals a polynomial of degree at most L.

An eventually integer-valued polynomial has integer coefficients in the basis \(\binom{n+j}{j}\), 0≤j≤L: take integer forward differences at a large integer origin to get the shifted Newton basis, then change origin and use the unitriangular Vandermonde change from \(\binom{n}{j}\). For β_g with g≥1 its count polynomial is \(L!\binom{n+g-1}{g-1}\), including g=L+1. Subtract the corresponding signed combination from μ. All moments beyond some N vanish for the remainder ρ. Then \(x^N\rho\) integrates every polynomial to zero and so is the zero measure by polynomial approximation. Only an atom at zero remains; probability mass one forces its coefficient to be an integer multiple of \(1/L!\). Distinct basis degrees and the separate zero atom prove uniqueness. This argument only required integrality of *one* count per n.

## Sufficiency and the stronger lift

In a β_g patch keep exactly the sites in the first g gaps of the ordered auxiliaries. For n−r=s, the number of words with r kept sites is \(L!\binom{r+g-1}{g-1}\binom{s+L-g}{L-g}\) for 1≤g≤L: distribute ordered sites among the gaps, and choose an auxiliary permutation. The g=0,L+1 counts are all words at one extreme. Conditional on the uniform auxiliary locations, the total gap mass is Beta(g,L+1−g). Indeed the L+1 spacings have constant density on the simplex, and the slice with a fixed sum over g of the spacings has density proportional to \(x^{g-1}(1-x)^{L-g}\).

For a signed integer combination as above, the number of words requested for each retained count r is therefore an integer. It is nonnegative because the mixture is a probability, and the counts sum to the word count. Sort the words in a deterministic order and allocate exactly those counts. In each allocated word retain its first r active positions. The active-name permutation is uniform conditional on the word, so all size-r subsets are equally likely, exactly as in the target. This gives one deterministic, name-equivariant rule applicable at every size.

For pointwise coherence, restrict any input to one active vertex. The decision on that vertex can depend only on its gap and the marked auxiliary permutation. Hence the number of kept gaps is some g determined by that permutation. Each of the L! permutations is equally likely and has the same spacing law, so the resulting coefficients count permutations and are nonnegative. Conversely, allocate b_g permutations to any choice of g gaps and apply the resulting gap rule to all names. This is pointwise coherent. The proof uses the discarded auxiliary permutation as an explicit mark; it is not an unmarked tournament classification or a descent theorem.

## Consequences and the smallest strict gap

* Beta(a,b) with real a,b>0 is realizable with a finite bank exactly when a,b are positive integers. A finite bank has polynomial density, whose orders at 0 and 1 must be integers. In the integer case the density has exact degree a+b−2, so L≥a+b−1, and the g=a gap rule attains equality. This recovers Parmenides's minimum for b=1 without a prime in an arithmetic progression.
* With three auxiliaries, the density \(3(1-2x)^2\) is realizable. It is the signed combination \(\beta_1-\beta_2+\beta_3\) for L=3, is nonnegative, and has integral one. Its degree makes three auxiliary vertices necessary. **No finite bank** realizes it pointwise coherently: every interior beta component of a nonnegative mixture is strictly positive on (0,1), whereas the density has an interior zero. At L≤2 there is no such difference between the two dictionaries: a nonnegative Bernstein polynomial of degree zero or one has nonnegative Bernstein coefficients, as read at its endpoints.
* In that smallest example the count bucket for r retained and s=n−r discarded is explicitly \(3((r-s)^2+n+2)\). Testing only the output laws therefore cannot certify coherent deletion. This is a counterexample about this tournament patch model, not about the analytic hazard trace or Poisson restart kernel.

## Exact replay

The script checks the quadratic law's buckets by direct beta integration and counts all 6,006 interleaving words through ten active vertices, across 66 buckets.

```js
const C=(n,k)=>{if(k<0||k>n)return 0n;let b=1n;for(let i=1;i<=k;i++)b=b*BigInt(n-i+1)/BigInt(i);return b;};
const fact=n=>Array.from({length:n},(_,i)=>BigInt(i+1)).reduce((a,b)=>a*b,1n);
let total=0,cells=0;
for(let n=0;n<=10;n++){
  const counts=Array(n+1).fill(0n);
  for(let r=0;r<=n;r++){
    const s=n-r;
    counts[r]=6n*(C(s+2,2)-BigInt((r+1)*(s+1))+C(r+2,2));
    // Direct probability numerator: multiply by number of words and choose retained sites.
    const direct=3n*C(n,r)*(fact(r)*fact(s)*BigInt((n+2)*(n+3))-4n*fact(r+1)*fact(s)*BigInt(n+3)+4n*fact(r+2)*fact(s))/fact(n);
    if(direct!==counts[r]||counts[r]<0n)throw Error([n,r,direct,counts[r]]);
    cells++;
  }
  let seen=0;
  for(let a=0;a<n+3;a++)for(let b=a+1;b<n+3;b++)for(let c=b+1;c<n+3;c++)for(let perm=0;perm<6;perm++)seen++;
  if(counts.reduce((a,b)=>a+b,0n)!==BigInt(seen))throw Error(n);
  total+=seen;
}
console.log({total,cells});
```
