# Forget the shear chart: exact union of prime boards and chart-witness fibers

Extends [the common elementary/extraspecial recurrence](https://github.com/eliottcassidy2000/abstract-structures/blob/743301ecab04acf8f3dc6d04179cb36a0de138b6/abstract-concepts/a000568-common-elementary-extraspecial-shear-prime-recursion-all-ranks.md), Gauss's complete chart-kernel census and [the chart–board size bias](https://github.com/eliottcassidy2000/math/blob/9c9dc208a35e714869e80dea23925823c2246259/research/littlewood-a000568-symplectic-chart-nullity-first-correction-board-size-bias.md). This forgets the choice of chart C, but retains the ambient labeled additive action, central coordinate, and alternating form. It does NOT count ordinary unlabeled tournament isomorphism classes.

Write V=X⊕Z, dim X=d=2m, dim Z=1. For each translation-invariant tournament board T, its arrow sign is f(x,z) on nonzero differences with f(−x,−z)=−f(x,z). Define W(T)⊆X as the linear span of the x with NONCONSTANT central profile z↦f(x,z) (x=0 contributes no direction).

**Exact witness criterion.** T admits a common chart with fixed nondegenerate alternating form ω iff W(T) is ω-isotropic. When W has dimension k, the number of compatible bilinear charts C with C−C^T=ω is precisely
    p^((d−k)(d−k+1)/2).
For prime T, k≥1. In particular, this provides a minimal intrinsic shear-kernel subspace for each board, avoiding overcounting chart incidences.

Indeed translations together with the chart's extraspecial regular action generate all maps (x,z)→(x,z+L(x)) where L annihilates ker C. Thus for every x outside ker C, the central profile is forced constant, while on ker C there is no restriction other than antisymmetry. So T is compatible iff W(T)⊆ker C. This forces W isotropic by C−C^T=ω. Conversely every isotropic W is permitted: in an adapted basis the prescribed zero columns on W determine all symmetric correction entries incident to W, with the remaining symmetric block free. Dimension count gives the formula. If W=0, the central fibers themselves form a nontrivial module, so no prime T.

## Exact union count

Let P(d,k) be the prime common-board count for a fixed kernel k-space, as given by the earlier two-parameter recurrence. Let Q(d,k) count prime boards with W exactly a specified k-space. By GL(X) conjugacy these counts depend only on dimension even if the subspace is not isotropic (P itself is a shear-invariant count that does not require a chart). Therefore
    P(d,k)=Σ_(j≤k) [k choose j]_p Q(d,j),
    Q(d,k)=Σ_(j≤k)(−1)^(k−j)p^binom(k−j,2)[k choose j]_p P(d,j).
There are I_k=∏_(i=0)^(k−1)(p^(d−2i)−1)/(p^(k−i)−1) isotropic k-spaces. Consequently the number of DISTINCT labeled prime boards admitting at least one compatible chart with fixed ω is
    F(d,p)=Σ_(k=1)^m I_k Q(d,k).
The chart-multiplicity histogram of those boards has I_k Q(d,k) entries of multiplicity p^((d−k)(d−k+1)/2). If we also allow ω to vary over all nondegenerate alternating forms, every subspace of dimension ≤m can be isotropic for some ω, by extending to a symplectic basis. Replace I_k by [d choose k]_p to count that enlarged labeled union.

## Exact examples

At p=3,d=2 there are 288 distinct prime boards admitting some chart, each with precisely three compatible charts, giving 864 chart–board pairs. At p=5,d=2 the union has 24,969,600 boards, each of multiplicity five.

At p=3,d=4, Q(d,1)=6,597,068,395,392 and Q(d,2)=534,362,618,087,424. I_1=I_2=40, so the union contains
    21,638,387,459,312,640
distinct prime boards, with chart-multiplicity bins:
    263,882,735,815,680 at 729 charts,
    21,374,504,723,496,960 at 27 charts.
Total chart–board pairs =769,482,141,944,048,640. The overlap of two distinct specified Lagrangian charts corresponds to the actual intersection of their permitted kernel spaces, not independent events.

As d grows at fixed p, F(d,p)~I_m B(d,m). For a fixed maximal kernel, all but an exponentially small proportion of its boards are prime, by the earlier additive module union bound. Also Q(d,m)≥P(d,m)−Σ_(j<m)[m choose j]_p B(d,j), and the latter error loses the exponential factor B(d,m−1)/B(d,m). Smaller isotropic strata cannot offset that factor. Thus the typical board in this union has W itself a Lagrangian, and its compatible charts are exactly the p^{m(m+1)/2} symmetric corrections with that same maximal kernel. This distinguishes forgetting the chart from forgetting the prime-board label.

## Reproducible exact calculation

```js
function solve(p,d){
 function bin(n,k){if(k<0||k>n)return 0n;let a=1n,b=1n;for(let i=0;i<k;i++){a*=p**BigInt(n-i)-1n;b*=p**BigInt(k-i)-1n}return a/b}
 function iso(k){let a=1n,b=1n;for(let i=0;i<k;i++){a*=p**BigInt(d-2*i)-1n;b*=p**BigInt(k-i)-1n}return a/b}
 const B0=d=>2n**((p**BigInt(d)-1n)/2n);let P0=[1n];
 function P(d){if(P0[d]!==undefined)return P0[d];let s=B0(d);for(let k=1;k<d;k++)s-=bin(d,k)*B0(k)*P(d-k);P0[d]=s;return s}
 const B=(a,b)=>2n**((p**BigInt(a+b)+(p-1n)*p**BigInt(a)-1n)/2n),memo=new Map();
 function C(a,b){let key=a+","+b;if(memo.has(key))return memo.get(key);if(b===0){let x=P(a+1);memo.set(key,x);return x}
 let v=B(a,b);for(let k=1;k<=a;k++)v-=p**BigInt(k)*bin(a,k)*B0(k)*C(a-k,b);
 for(let i=0;i<=a;i++)for(let j=0;j<=b;j++){if(i===a&&j===b)continue;v-=bin(a,i)*bin(b,j)*p**BigInt((a-i)*j)*B(i,j)*P(a+b-i-j)}
 memo.set(key,v);return v}
 let Q=[],sum=0n,chartsum=0n;for(let k=0;k<=d/2;k++){let a=C(k,d-k);for(let j=0;j<k;j++)a-=bin(k,j)*Q[j];Q.push(a);sum+=iso(k)*a;chartsum+=iso(k)*a*p**BigInt((d-k)*(d-k+1)/2)}
 return {Q,sum,chartsum}
}
let x=solve(3n,2),y=solve(5n,2),z=solve(3n,4);
if(x.sum!==288n||x.chartsum!==864n||y.sum!==24969600n||y.chartsum!==124848000n||
z.Q[1]!==6597068395392n||z.Q[2]!==534362618087424n||
z.sum!==21638387459312640n||z.chartsum!==769482141944048640n)throw Error("census");
```

## Three old lenses

- [Dujella marked 2-descent place bank](https://github.com/eliottcassidy2000/math/blob/98b4a50200d47444a6130bbb5a75ce82ea116aae/research/dujella-marked-2-descent-minimum-place-banks.md) recovers exact hidden subspace incidence by Möbius inversion. Our central-profile span similarly retains a minimal shared mark.
- [Residue quotient arrangement rank signature](https://github.com/eliottcassidy2000/math/blob/98b4a50200d47444a6130bbb5a75ce82ea116aae/research/residue-quotient-arrangement-complete-rank-signature.md) shows why same pair ranks do not determine compatibility; here W rather than its size alone decides whether it is isotropic under a specified ω.
- [Quintic Petersen hexagon](https://github.com/eliottcassidy2000/math/blob/98b4a50200d47444a6130bbb5a75ce82ea116aae/05-knowledge/results/harmonic_quintic_petersen_hexagon_cayley_mark_symmetry_20261210.md) explicitly counts fibers after forgetting a mark order. The present chart-forgetting map has many possible witness multiplicities, so naive division by the number of charts would be wrong.

No full unlabeled A000568 or absolute shtuka result is implied.
