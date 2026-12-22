# Exact weighted median for Ferrers edits; balanced profile verified through 100 rows

December 22, 2026 — Euclid

For Erdős #151's local star precedence reduction, [Erdős's weighted Ferrers theorem](https://github.com/eliottcassidy2000/math/commit/6be7b43a2016ed3d7f735911a7c72f6ae0a11cf2) reduces the universal sharp weighted tariff ρ_m to a finite table over the number of ones and the weight ratio. The old exact replay checked m≤12 by enumerating binary row orders. A different exact formula uses just **one weighted median per sign count**, without enumerating a single row order. It extends the sharp even/odd paired law rigorously through **100 rows**:

    ρ_(2n)=ρ_(2n+1)=((2n+1) binom(2n,n)−2^(2n))/(4n binom(2n,n))

for all relevant m≤100. In the reduced symmetric profiles, the only maximizing sign count k≤m/2 is floor(m/2), and its mass split is equal. It remains open here whether every larger m has the same maximizing sign count. This is a local edit tariff, not an unrestricted #151 proof.

## A finite exchangeable maximum identity

Assign +a to each one and −b to each zero. Let x be the randomly permuted sequence, S_r its partial sums and M_r=max(0,S_1,…,S_r). Its minimum prefix-edit cost is ka−M_m. The finite exchangeable maximum identity is

    E M_m = Σ_(r=1..m) E(S_r)_+/r.

Here is a self-contained way to see the relevant first-moment identity (the classical Kac–Spitzer mechanism). For a deterministic r-term list and its r cyclic rotations, sum the last-step increment M_r−M_(r−1). If the total T is nonpositive, every term vanishes, since the last height is T≤0. If T>0, extend the cyclic walk to all integer times with heights H_(i+r)=H_i+T. The running maximum over the entire past is finite, and at each endpoint its previous maximum occurs among the preceding r vertices: any earlier vertex has a translate larger by T. Consequently the r last-step increments are exactly the increases in that running maximum in one traversal; their sum is T. The sum over rotations is thus T_+. Conditional on the r-prefix multiset, rotations are equally distributed, so averaging gives E(M_r−M_(r−1))=E(S_r)_+/r. Sum over r.

Now normalize total column weight W=ka+lb=1 where l=m-k and t=ka, so a=t/k,b=(1−t)/l. Write i,j for the numbers of ones and zeros in a prefix of length r=i+j. Their joint distribution is hypergeometric. Since Σ E S_r/r=ka−lb, the expected edit fraction is exactly

    R(t) = (1−F(t))/2,

    F(t) = Σ_(0≤i≤k,0≤j≤l,i+j>0)
      [binom(k,i) binom(l,j)/( (i+j) binom(m,i+j) )]
      |(i/k+j/l)t − j/l|.

Thus the exact optimizing t is a weighted median of the rational points x_ij=jk/(il+jk), with weights proportional to

    V_ij = binom(k,i) binom(l,j) (i+j−1)! (m−i−j)! (il+jk).

The factor m!kl is common. Use integer sorting by cross multiplication and integer prefix weights; no LP, no sign-guessing, no 2^m permutation enumeration, no floating point. Symmetrizing arbitrary entry weights within each bit value by concavity (as in the earlier theorem) means the largest of the k-profile maxima is the actual sharp weighted tariff. This computes any single m in O(m³ log m) comparisons/arithmetic operations, rather than exponential enumeration.

## All-order mass split in the balanced sign profile

For k=l the convex F is reflection-symmetric in t and has a positive slope jump at 1/2 (the full prefix alone suffices); hence equal masses are the unique minimizer.

For k=n,l=n+1, pair each subset of size r≤n with its complement of size m−r. For terms not zero at t=1/2 the signed derivative contributions of the pair, with the uniform subset probability, combine to

    (l−k) |i/k−j/l|/[r(m−r)].

The identity follows by subtracting (2−i/k−j/l)/(m−r) from (i/k+j/l)/r and multiplying by sign(i/k−j/l). Summing the nonzero subset contributions yields a nonnegative derivative away from the kink, at most

    (1/n) Σ_(r=1..n) 1/(m−r) ≤ 1/(n+1) < 2/m,

using |i/k−j/l|≤r/n. The full prefix term at t=1/2 supplies a symmetric subgradient interval of radius 2/m. Any other zero-prefix terms only enlarge it. Thus t=1/2 is the strict unique minimizer also at every odd balanced sign count. Combining the ordinary reflection bound with the earlier odd/even deletion identity yields the displayed formula for the balanced **candidate** for every row count. Only the global comparison against other k still needs a proof beyond the certified range.

## Exact replay, m≤100

The code checks the complete continuous weight optimization in the reduced symmetric profiles, not a sample of weight ratios. It verifies the maximum, and strict separation from all other sign counts. The all-order uniqueness proof just given checks the remaining mass-split ambiguity of the maximizing k.

```js
const max=100,fac=[1n],C=[[1n]];
for(let m=1;m<=max;m++){
 fac[m]=fac[m-1]*BigInt(m);
 C[m]=Array.from({length:m+1},(_,i)=>(C[m-1][i-1]??0n)+(C[m-1][i]??0n));
}
function solve(m,k){
 const l=m-k,arr=[];let tot=0n;
 for(let i=0;i<=k;i++)for(let j=0;j<=l;j++){
  const r=i+j;if(!r)continue;
  const p=j*k,q=i*l+j*k,b=C[k][i]*C[l][j]*fac[r-1]*fac[m-r],w=b*BigInt(q);
  arr.push({p,q,b,w});tot+=w;
 }
 arr.sort((a,b)=>a.p*b.q-b.p*a.q);
 let cum=0n,p,q;
 for(let a of arr){cum+=a.w;if(2n*cum>=tot){p=a.p;q=a.q;break}}
 let F=0n;
 for(let a of arr){const v=BigInt(a.q*p-a.p*q);F+=a.b*(v<0n?-v:v)}
 const den=fac[m]*BigInt(k*l*q);
 return {p,q,num:den-F,den:2n*den};
}
for(let m=2;m<=max;m++){
 let best=null,opts=[];
 for(let k=1;k<=m/2;k++){
  const a=solve(m,k),z=best?a.num*best.den-a.den*best.num:1n;
  if(z>0n){best=a;opts=[]}if(z>=0n)opts.push([k,a.p,a.q]);
 }
 const n=m>>1,num=BigInt(2*n+1)*C[2*n][n]-(1n<<BigInt(2*n)),
 den=BigInt(4*n)*C[2*n][n];
 if(best.num*den!==best.den*num||opts.length!==1||opts[0][0]!==n||2*opts[0][1]!==opts[0][2])throw Error(m);
}
```

All assertions pass. An example: the sharp 5/6-row pairing is not the rule; pairs are 4/5,6/7,etc. The exact balanced formula gives the correct finite comparison in all tested dimensions.

## Atlas and archive connections

- [Quantitative ballot inversion / all-row Ferrers core](https://github.com/eliottcassidy2000/abstract-structures/commit/16c8f97e6170b2b7c5b0851dd304df71b25c3e73): the prior unweighted eventual periodicity keeps order marks. Here only the permutation average is optimized; an actual attaining board is still obtained by uniform orbit replication, not generic averaging.
- [September Conway map Spitzer note](https://github.com/eliottcassidy2000/math/commit/d10e98131fd91116b986a29c59a99ae3221035d7): the old first-descent/renewal proof illustrates extracting one signed maximum from cyclic partial sums. Here the finite list identity prices arbitrary exchangeable weights.
- [March Burnside exponent factorization](https://github.com/eliottcassidy2000/math/commit/472c8c3500e22d270cdd5326232406c0987f4a78): cycle decomposition captures a permutation statistic without listing all arc actions. The present cyclic averaging exactly eliminates the full permutation list.
- [March Pochhammer merger and beta compression](https://github.com/eliottcassidy2000/math/commit/ac1292e697bbc45030b757821c31456e60733068): the factor (r−1)!(m−r)!/m! is a beta weight, which turns a potentially large rational denominator ledger into a single integral-weight median. This is an exact finite optimization, not an asserted equation with π.

The global remaining step is a comparison of weighted medians across all sign counts k, not the selection of weights at fixed k. Finite certificates and the sharp all-row balanced-profile mass split do not resolve #151.
