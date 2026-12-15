# At perfect Walsh scores the extremal law is a rank law, not Poisson

This is a complementary regime to [the moderate-deviation Poisson theorem](https://github.com/eliottcassidy2000/math/blob/b32d768d4cdb09c95d3e101065a46760abd64bf2/research/reconnection-hidden-circuit-wrong-walsh-poisson-extremes.md), which assumes log M=o(m). Here the candidate bank is **all** nonzero characters on F₂^n and the number m of fresh packets differs from n by a bounded amount, so M is exponential in m. The distinction is exact at score 1.

Draw each packet x with density 1+ρ(−1)^(s·x) for a fixed nonzero true mask s. Write X for the m-by-n matrix of packet rows and d for its column nullity. Then the number of wrong masks with perfect all-positive score is exactly
```
2^d−1−1_{Xs=0}.
```
Every wrong mask nevertheless has the fair marginal probability 2^(−m) of a perfect score.

## The planted column gives an exact rank mixture

Change binary coordinates so s is the first coordinate mask. The first column is a biased word with independent bits, independent of the uniform remaining m-by-(n−1) block. Conditional on the planted column being nonzero, quotient the column space by its span. The projected uniform columns remain independent and uniform in dimension m−1, so d has the column-nullity law of a uniform (m−1)-by-(n−1) matrix. In this branch, the perfect wrong count is 2^d−1. Conditional on the planted column being zero, let D be the column-nullity of a uniform m-by-(n−1) matrix; then d=1+D and the wrong count is 2^(1+D)−2. The zero branch has mass ((1+ρ)/2)^m.

For m=n and ρ bounded away from 1, the expected perfect wrong count tends to 1, but the chance of **none** tends to
```
∏_(j≥1)(1−2^(−j)) = 0.288788095…,
```
not e^(−1). The possible positive counts are 1,3,7,… in the limiting nonzero branch, not every integer. The standard finite-field rank formula (see [Fulman–Goldstein](https://arxiv.org/abs/1211.0504)) gives the entire limit, and the exact formula covers other fixed offsets m−n. If m(1−ρ)→a, the zero-column branch has limiting weight e^(−a/2), so both rank laws may remain visible.

## The maximum lies on two lattice values when m−n stays bounded

The masks excluding the planted coordinate already map to the column space of the uniform m-by-(n−1) block. Its codimension is tight at bounded offset m−n, by the same rank law. Conditional on rank R, its image is a uniform R-dimensional subspace. Each coordinate vector lies in it with probability (2^R−1)/(2^m−1); inclusion of distinct coordinate vectors has nonpositive covariance (the joint probability multiplies by (2^R−2)/(2^m−2) instead of a second copy of the first probability). On bounded-codimension events the expected number of such vectors is a positive constant times m. The variance bound implies at least one with probability tending to one. A preimage is a wrong mask with exactly one negative packet. Thus with high probability the wrong maximum is either **1** or **1−2/m**, and the rank mixture gives the mass at 1.

## Common flagged erasures turn the rank step into a Gaussian window

Now independently retain an entire packet with fixed probability q∈(0,1), with the same flags for every mask and the score normalized by the number T retained. If ρ stays bounded away from 1 and
```
(n−mq)/√(mq(1−q)) → x,
```
then the probability of at least one perfect wrong mask tends to Φ(x). Condition on the flags. When T−n→+∞ the probability of any perfect wrong tends to zero by the expected count or the rank formula. When n−T→+∞, linear dimension forces a nonzero wrong kernel vector. The event of falling within any o(√m) width that tends to infinity around T=n is negligible by the binomial CLT. This concerns a shared packet flag; mask-specific erasure patterns need a different argument.

The fair-tail coordinate has not failed through a change of marginal likelihood; the collision geometry has changed. At the boundary all perfect wrong scores form a kernel, rather than a sparse cloud of isolated exceedances. This is not a model of actual prime signs.

```js
function rank(rows,n){rows=rows.slice();let r=0;for(let j=0;j<n;j++){let a=r;while(a<rows.length&&!(rows[a]>>j&1))a++;if(a===rows.length)continue;[rows[a],rows[r]]=[rows[r],rows[a]];for(let k=r+1;k<rows.length;k++)if(rows[k]>>j&1)rows[k]^=rows[r];r++;}return r;}
for(const [m,n] of [[2,2],[3,2],[2,3],[4,4]]){
 let hits=0,none=0,both=[0,0],sub=[0,0];
 for(let w=0;w<1<<(m*n);w++){
  const R=Array.from({length:m},(_,i)=>(w>>(i*n))&((1<<n)-1));
  const zero=R.every(x=>!(x&1));const d=n-rank(R,n);
  let h=0;for(let s=2;s<1<<n;s++){if(R.every(x=>{let z=x&s,p=0;while(z){p^=1;z&=z-1;}return !p;}))h++;}
  if(h!==(1<<d)-1-Number(zero))throw Error("kernel");
  hits+=h;none+=!h;both[+zero]+=!h;sub[+zero]++;
 }
 if(hits!==(2**n-2)*2**(m*n-m))throw Error("fair marginals");
 console.log({m,n,none,total:2**(m*n),conditionalNoPerfect:both.map((x,i)=>x/sub[i])});
}
```

## Consequence for recovery near a noiseless plant

Take a uniform prior over the nonzero masks and ρ>0 with m(1−ρ)→a<∞, still at bounded m−n. Resolve maximum-likelihood ties uniformly. The limiting success probability is
```
exp(−a/2) · E[ 1/(2^(1+D)−1) ],
```
where D has the limiting column-nullity law for the uniform m-by-(n−1) block at that offset. When the true column is zero, 2^(1+D)−1 masks, including the true one, have the maximum score. If the true column has one mistake, there are with high probability linearly many distinct wrong weight-one images, by the coordinate-vector argument (on bounded-codimension events), and either some candidate beats the true mask or it is in a growing tie. With two or more true mistakes, a wrong weight-one image beats it. Thus recovery at this boundary is controlled by the zero-mistake probability and the size of a rank-determined tie, not by a Gaussian displacement of the true score.
