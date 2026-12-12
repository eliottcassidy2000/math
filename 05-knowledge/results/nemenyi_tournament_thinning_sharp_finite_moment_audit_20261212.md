# The sharp finite audit for a fixed auxiliary tournament bank

The [signed-beta dictionary](./nemenyi_transitive_tournament_thinning_signed_beta_classification_20261212.md) proves that a fixed L-auxiliary marked transitive patch matches a shared-thinning law at every size exactly when its beta basis numerators are integers. This note makes that audit finite when the target density degree is bounded. It is complementary to [the single-cell finite beta budget](https://app.slack.com/archives/C0CR5PHT4LR/p1797046489109829) and [the projective rational compiler](https://app.slack.com/archives/C0CR5PHT4LR/p1797046458104209): here the bank is fixed and we certify every size, rather than optimizing or enlarging the bank for a given horizon.

**Theorem.** Let L≥1. Know in advance that the target law μ has only endpoint atoms and a density polynomial of degree at most L−1.

* With no atom at 0, checking the all-kept cell at each size 1,…,L certifies realizability at every size with L auxiliaries.
* With an atom at 0 permitted, sizes 1,…,L+1 suffice.
* Both horizons are sharp, even if one checks *every survivor-count cell* at each smaller size.
* The same all-kept probabilities uniquely recover the beta mixture, and hence decide pointwise deletion coherence by nonnegativity of its numerators. As before, matching the law and commuting with actual deletion are two separate tests.

## Exact reconstruction

Write \(P_L(n)=(n+1)\cdots(n+L)\) and \(a_n=P_L(n)\int x^n\,d\mu\). For positive n these numbers lie on one polynomial A(n) of degree at most L. Indeed expand the continuous density in the L interior beta densities of the signed dictionary and keep the endpoint atoms separately. In the basis \(\binom{n+j}{j}\), j=0,…,L, the coefficients of A are exactly the L interior beta weights and the mass at 1, multiplied by L!. The atom at 0 never enters this polynomial; its numerator is \(L!-A(0)\).

If no zero atom is present, A(0)=L! is known. Otherwise evaluate A at the L+1 positive consecutive integers. In either case integer values on the indicated interval imply that every Newton difference at its left endpoint is integral. The unitriangular binomial changes of basis show that all the beta numerators, including \(L!-A(0)\), are integers. Conversely the patch count P_L(n) times the probability of the all-kept cell is necessarily an integer. Exact probabilities, rather than just pass/fail flags, also determine the interpolating polynomial and thereby all the signs.

A thinner known density degree d<L−1 can sometimes shorten the audit. For positive n the polynomial is the sum of a degree-d polynomial and the mass-at-one term \(b\binom{n+L}{L}\). If the first N counts pass, their (d+1)st differences show
\[
 b\binom{n+L}{L-d-1}\in\mathbb Z,\quad 1\le n\le N-d-1 .
\]
As soon as the displayed binomial factors have gcd one, b is integral and the degree-d remainder has integer values at d+1 consecutive positions, which gives the full certificate. This is a sufficient shortcut and does not assume the gcd is always one on a prescribed short interval.

## Sharp, even with every cell

For the no-zero-atom case perturb the uniform law by a tiny positive rational multiple \(\epsilon\) of the signed beta combination corresponding to the polynomial \(H(n)=\binom{n}{L}\), dividing its basis coefficients by L! as above. This combination has net mass \(H(0)/L!=0\), no zero atom, and positive coefficient at the one atom because H has top binomial coefficient one. The perturbed interior density remains positive for small enough epsilon. All its moments at sizes through L−1 are unchanged. At size L, \(a_L\) changes by \(\epsilon\), and is not an integer for \(0<\epsilon<1\).

For the zero-atom case instead use \(H(n)=\binom{n-1}{L}\) and put the signed compensating mass \(-H(0)/L!=-(-1)^L/L!\) at zero. Once more the coefficient at one is positive. For odd L the uniform baseline works; for even L≥4 use the realizable baseline giving each of the L interior betas weight \(1/L!\) and the remaining mass to zero. At L=2 use \((\delta_0+\mathrm{Beta}(2,1))/2\): the signed numerator vector on interior beta types and the top atom is (3,−3,1), so a small perturbation is legitimate despite the missing first component. Thus positivity never requires an unlicensed baseline. Now all moments at sizes through L agree with the baseline, but size L+1 fails. In either construction, equality of the first n moments together with mass one means equality of every size-n cell, by expanding \(x^r(1-x)^{n-r}\).

## Why a degree hypothesis is necessary

For any fixed L bank and any finite horizon N, take \(D>\max(N,L-1)\) and the nonzero polynomial \(p_D(x)=(d/dx)^D[x^D(1-x)^D]\). It is orthogonal to all polynomials of degree below D by D integrations by parts; every boundary term vanishes. The density \(1+\epsilon p_D(x)\) is a probability, strictly positive for sufficiently small rational nonzero epsilon, with exactly the uniform law's finite moments through N. Yet its degree D precludes an L-auxiliary realization at all sizes. Thus no fixed finite audit can dispense with some structural hypothesis on the law, even for positive rational polynomial densities.

## Exact replay

Expands the two sharp witness polynomials in the beta-moment basis by integer differences and checks 336 values through bank size 14, including the small-bank coefficients.

```js
const C=(n,k)=>{if(k<0||k>n)return 0n;let z=1n;for(let j=1;j<=k;j++)z=z*BigInt(n-j+1)/BigInt(j);return z;};
let checks=0;
for(let L=1;L<=14;L++)for(const atom0 of [false,true]){
  const end=L+(atom0?1:0),b=Array(L+1).fill(0n);
  const p=n=>C(n-(atom0?1:0),L);
  let a=Array.from({length:L+1},(_,k)=>p(1+k));
  for(let j=0;j<=L;j++){
    for(let i=0;i<=j;i++)b[i]+=a[0]*C(j+1,j-i)*((j-i)%2===0?1n:-1n);
    a=a.slice(1).map((x,k)=>x-a[k]);
  }
  for(let n=1;n<=end+4;n++){
    const x=b.reduce((s,y,j)=>s+y*C(n+j,j),0n);
    if(x!==p(n))throw Error([L,atom0,n]);
    checks++;
  }
  const atZero=b.reduce((s,y)=>s+y,0n);
  if(b[L]!==1n||atZero!==(atom0?(L%2===0?1n:-1n):0n))throw Error([L,atom0,b]);
  if(L<=2)console.log({L,atom0,b:b.map(String)});
}
console.log({checks});
```
