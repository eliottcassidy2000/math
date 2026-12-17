# A parity-breaking arithmetic target for the Hardy–Littlewood triangle deficit

The [unlabelled tournament lift](https://github.com/eliottcassidy2000/math/blob/1e2e3bf3b7b3b9ea83ad8c81896149a23b87e1da/research/dirichlet-grh-unlabelled-optimal-triangle-defect-tower.md) gives exactly Δ(x)=binom(|π₂(x)−floor(κ Li₂(x))|+1,2), where π₂ counts prime pairs p,p+2 with p≤x, κ=2∏_(p>2)(1−1/(p−1)²), and Li₂(x)=∫₂ˣdt/(log t)². The target Δ=o((x/log²x)²), or equivalently Δ=o(N²) on that tower, is Hardy–Littlewood's twin-prime asymptotic. Here is a reduction to a different arithmetic configuration, with its exact constant, and an explicit account of the parity mode that the standard sieve leaves open.

## Concrete alternative target: balanced prime determinant two

Write n=pq with primes p<q and retain it only if
```
1/3 ≤ log(p)/log(pq) ≤ 2/5.
```
Let J(x) count such n≤x with n+2=rs an independently retained product of two primes r<s. This counts one solution per n of rs−pq=2 in this region, equivalently a determinant-two matrix with four prime entries. Let I=∫_(1/3)^(2/5) dt/[t(1−t)]=log(4/3).

**Conditional reduction.** Under the generalized Elliott–Halberstam hypothesis (GEH) as used in the [Bombieri asymptotic sieve, two applications](https://terrytao.wordpress.com/2016/07/17/notes-on-the-bombieri-asymptotic-sieve/), the following are equivalent:
```
Δ(x)=o((x/log²x)²);
J(x) ~ κ log²(4/3) x/log²x.
```
The determinant problem needs its predicted asymptotic, not just infinitely many solutions nor a positive lower bound with an unspecified constant. GEH and the determinant asymptotic are separate hypotheses; the tournament construction and GRH do not establish either. In particular this use of the Bombieri sieve is not a theorem under a fixed level strictly less than one.

## Derivation: two normalized inputs, one undetermined direction

Use A(n)=Λ(n), and B(n)=(log n)/I on the retained semiprimes, zero elsewhere. The normalization makes the average of each input 1. Put
```
M_ab(x) = Σ_(n≤x) a(n)b(n+2),        a,b ∈ {A,B};
δ(x) = M_AA(x)/(κ x).
```
On EH, the one-sided Bombieri sieve with shifted prime weight computes the parity-balanced sum M_AA+M_BA = 2κ x+o(x). Interchanging the two sides and using shift −2 gives M_AA+M_AB = 2κ x+o(x). The B weight sits in the even sector: the same sieve coefficient is complemented, not copied. For the second application under GEH, use shifted normalized bulk semiprimes as the input sequence on the right, and the two calibrated weights on the left. It gives M_AB+M_BB = 2κ x+o(x). This is the same two-application argument behind the prime determinant and rough-Möbius reductions in [Tao's account](https://terrytao.wordpress.com/2016/07/17/notes-on-the-bombieri-asymptotic-sieve/). One may first use smooth weights compactly supported away from the endpoints of the ordered factor simplex; the stated interval follows by upper and lower smooth approximations because the simplex measure has no atoms there and the relevant counts are nonnegative. The interior window excludes microscopic factors; an unrestricted semiprime weight is not interchangeable in this argument.

In matrix form the result is
```
M(x)/(κ x) =  [ 1  1 ]  +  (δ(x)−1) [  1  −1 ]  + o(1).
              [ 1  1 ]              [ −1   1 ]
```
Thus the mass direction (1,1) is calibrated. Its orthogonal direction (1,−1), which distinguishes prime from semiprime, is not. All three known sums have the same rank-one null direction. Positivity alone allows 0≤δ≤2 up to o(1); even matching both marginals fails to pin δ to 1. The determinant count reads the missing direction using the even-even entry, while the mixed counts see its opposite sign. This is why a parity-blind upper bound or a whole-board statistic that only retains the marginals cannot close the argument.

Higher prime powers in M_AA contribute O(√x log³x), since one side has O(√x log x) such inputs and each term has weight O(log²x). For both diagonal entries, discard n≤x/(log x)^3 at an O(x/log x) cost in the weighted sum, using the bound O(log²x) per term. Above that cutoff the product of logarithms is uniformly (log x)^2(1+o(1)). It follows that M_AA/(κ x)=π₂(x)/(κ x/log²x)+o(1) and M_BB/(κ x)=J(x)/(κ I² x/log²x)+o(1). No uniformity of δ on smaller scales is required for this conversion. Plugging into the matrix proves the equivalence.

In fact, let Δ_det be the optimal tournament deficit for the determinant births J(x) against floor(κ I² Li₂(x)). Under the same GEH hypothesis,
```
Δ_det(x)/I^4 − Δ(x) = o((x/log²x)²).
```
The normalized signed discrepancies agree to o(1), are bounded, and the linear part of binom(|D|+1,2) is negligible on the squared scale. This does not transfer a power-saving error in one conjecture into the other: the input here has only an o(x) error after Mangoldt weighting. The determinant formulation exchanges one unresolved prime-pair correlation for a balanced, arithmetic matrix count in a genuinely different carrier. The constraint that all four entries are prime remains the barrier to an unweighted matrix or graph argument.

## Fixed computation, not evidence of a limit

The interval can be implemented without logarithms in the membership predicate: for p<q it is exactly q≤p² and q²≥p³. The following replay counts the four entries in order prime–prime / prime–bulk / bulk–prime / bulk–bulk, excluding n=2 (which contributes to none).

| x | prime–prime | prime–bulk | bulk–prime | bulk–bulk |
|---:|---:|---:|---:|---:|
| 1,000,000 | 8,169 | 2,243 | 2,188 | 583 |
| 10,000,000 | 58,980 | 16,002 | 16,094 | 4,281 |
| 20,000,000 | 107,407 | 29,490 | 29,798 | 7,984 |

```js
function determinantAudit(limit){
 const composite=new Uint8Array(((limit+2)>>1)+1),sqrt=Math.floor(Math.sqrt(limit+2));
 for(let p=3;p<=sqrt;p+=2)if(!composite[p>>1])for(let n=p*p;n<=limit+2;n+=2*p)composite[n>>1]=1;
 const prime=n=>n===2||n>2&&(n&1)===1&&!composite[n>>1];
 const plist=[];for(let p=3;p<=limit+2;p+=2)if(prime(p))plist.push(p);
 const bulk=new Uint8Array(composite.length), first=[];
 for(const p of plist){
  if(p**2.5>limit+2)break;
  const qmin=Math.ceil(Math.sqrt(p**3)), qmax=Math.min(p*p,Math.floor((limit+2)/p));
  if(qmin>qmax)continue;
  let l=0,r=plist.length;while(l<r){const m=(l+r)>>1;if(plist[m]<qmin)l=m+1;else r=m;}
  for(let j=l;j<plist.length&&plist[j]<=qmax;j++){const q=plist[j],n=p*q;if(q*q<p*p*p||q>p*p||p>=q)throw Error("balance");bulk[n>>1]=1;}
 }
 let cnt=[0,0,0,0],weighted=[0,0,0,0],snapshots={};
 for(let n=3;n<=limit;n+=2){
  const a=prime(n)?0:bulk[n>>1]?1:-1, y=n+2, b=prime(y)?0:bulk[y>>1]?1:-1;
  if(a>=0&&b>=0){const k=2*a+b;cnt[k]++;weighted[k]+=Math.log(n)*Math.log(y);if(first[k]===undefined)first[k]=n;}
  if([999999,9999999,19999999].includes(n))snapshots[n+1]={cnt:cnt.slice(),weighted:weighted.slice()};
 }
 return {limit,cnt,weighted,first,snapshots};
}
console.log(determinantAudit(20000000));
```
