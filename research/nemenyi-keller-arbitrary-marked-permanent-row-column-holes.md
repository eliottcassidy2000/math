# Arbitrary finite marked holes in a dense separated CT pencil

2026-12-22. The [three-coin coprime rectangle](https://github.com/eliottcassidy2000/math/blob/6214560dc510fa8acde7a52b70d085a630b03a6c/research/nemenyi-keller-coprime-rectangle-three-coin-full-density.md) has no accidental monomial holes. In sharp contrast, a consecutive support can encode an arbitrary finite set of accidental holes while keeping the same asymptotic rank density as its all-positive version.

Let T=p-p(0)-p'(0)u=uR. After shifting the scalar input by p'(0), the CT matrix of (S/u-R)^j has entry in output k=j-n
```
(-1)^n binom(j,n) [u^k]R^n = (-1)^n binom(j,n) [u^j]T^n.
```
Thus an all-zero column and an all-zero row are dual monomial-support tests in T and R respectively, but their degree labels differ by n.

## Exact finite hole compiler

Fix integers q>=2,D>=2, a>qD and an arbitrary subset H of {2,...,D}. Choose rational
V=1+u+epsilon sum_{2<=d<=D,d notin H} u^d
with a sufficiently small strictly positive rational epsilon. Define U as the degree-D Taylor truncation of V^(1/q). Every coefficient of U is nonzero: at epsilon=0 it is binom(1/q,d), nonzero for every d; there are finitely many continuous polynomial coefficient conditions. Take R=u^a U. Then its support is the entire interval [a,a+D], including both endpoint and next-to-end terms. By the formal series identity U^q=V mod u^(D+1), the selected coefficients vanish exactly at H.

For k=qa+d, 0<=d<=D, a>qD implies **no other power n can contribute**: n<q has n(a+D)<qa and n>q has na>qa+D. Therefore row k is identically zero iff d in H. For j=q(a+1)+d the same argument for T=u^(a+1)U gives an identically zero column iff d in H. This conclusion persists through arbitrarily large future cutoffs; it is not merely a delayed pivot. All marked k,j are in the corresponding positive-support numerical semigroups since the full interval is available.

For q=2, cutoff J=2(a+1)+D, there are only powers n=0,1,2. Input degree bands are disjoint and output degree bands likewise, so every nonzero column has precisely one distinct output degree. The exact rank is 1+(D+1)+(D+1-|H|)=2D+3-|H|, versus 2D+3 for U_+ whose coefficients are the absolute values of U. Hence the difference in filtered rank within **one identical full support** can be prescribed from 0 to D-1. For general q the rank loss at the analogous cutoff is at least |H|, since all bands through q remain disjoint and positive coefficients have no cancellation.

## Same asymptotic rank density

Set N=a+D+1, the maximal degree of T. For input j=Nn-delta, 0<=delta<N, the maximal possible output k=j-n has coefficient proportional to [v^delta](1+b_1 v+...+b_D v^D)^n, after dividing out the nonzero top coefficient of T. Here b_1 is nonzero by the full support. For each fixed delta this is a polynomial in n of degree delta with top coefficient b_1^delta/delta!. Consequently it is nonzero for all sufficiently large n. The N-1 distinct leading degrees per input period supply density (N-1)/N, matching the elementary output upper bound. The positive version has exactly the same slope. This claim concerns the separated moving-pencil image only, not all Keller maps.

In particular there is no support-independent uniform finite bound on signed-hole rank losses across all support sizes, even among consecutive supports with the maximal possible density. The arbitrary finite pattern is encoded in actual signed coefficients, not just a residue count.

## Three archive connections
- [Prescribed phase holes in a homogeneous chart](https://github.com/eliottcassidy2000/math/commit/742928da78afebe70769ac713b10e85bae549092): exact named absence encoded by a monomial ideal; here the support stays fixed and signs enforce the holes.
- [March THM-217 binomial truncation](https://github.com/eliottcassidy2000/math/commit/29277e2d9f3b3c72bfd484dbc782dc8441f4691d): the archived finite binomial cancellation is computationally verified in its range; today's truncation is an exact formal root identity in every degree.
- [March tournament path-homology cancellation chains](https://github.com/eliottcassidy2000/math/commit/ac8657abca05a1c661c6a439c574a5cd1e8766b1): permitted linear combinations cannot be read from the support of individual paths. The same distinction here is between present coin compositions and the signed row functional.

## Modular construction replay
Every mask on {2,...,D}, D=2..9, q=2..5: 2,040 patterns and 18,424 exact coefficient checks modulo 1000003. This checks the isolated band compiler, not the analytic tail (proved above).
```js
const P=1000003,mod=x=>(x%P+P)%P,pow=(a,b)=>{let r=1;for(;b;b>>=1,a=a*a%P)if(b&1)r=r*a%P;return r};
function mul(a,b,D){let c=Array(D+1).fill(0);for(let i=0;i<=D;i++)for(let j=0;j+i<=D;j++)c[i+j]=mod(c[i+j]+a[i]*b[j]);return c}
function power(a,q,D){let b=Array(D+1).fill(0);b[0]=1;for(let n=0;n<q;n++)b=mul(a,b,D);return b}
let patterns=0,receipts=0;
for(let q=2;q<=5;q++)for(let D=2;D<=9;D++)for(let mask=0;mask<(1<<(D-1));mask++){
 let u,v;for(let eps=1;eps<P;eps++){
 v=Array(D+1).fill(0);v[0]=v[1]=1;
 for(let j=2;j<=D;j++)if(!(mask>>(j-2)&1))v[j]=eps;
 u=Array(D+1).fill(0);u[0]=1;
 for(let j=1;j<=D;j++)u[j]=mod((v[j]-power(u,q,D)[j])*pow(q,P-2));
 if(u.every(x=>x))break;
 }
 let w=power(u,q,D);
 for(let j=0;j<=D;j++){if(w[j]!==v[j])throw Error([q,D,mask,j]);receipts++}
 if(q===2){
 let rank=1+(D+1)+w.filter(x=>x).length;
 let pos=1+(D+1)+(D+1),holes=D+1-w.filter(x=>x).length;
 if(rank!==pos-holes)throw Error("rank");
 }
 patterns++;
}
console.log({patterns,receipts});
```
