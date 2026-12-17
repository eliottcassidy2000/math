# Two exact prime marks can make a superadditive Mondrian rounding gap

The [one-prime rounding law](https://github.com/eliottcassidy2000/math/blob/659f81e75d0c653e77940661b19f1e9e4d9b0ed3/research/mondrian-prime-frontier-two-deletion-rounding-law.md) removes one residue on each sign. When two marks are imposed, their deleted points can coalesce into a block of four. The resulting worst gap can exceed **even the sum of the two absolute single-mark maxima** (not just the sum of their increments).

## Compare deletions on one common baseline

Use the normalized gap-one boards 672a−275b=±1. Let p,q be distinct odd primes other than 5,11, require pq|a, and put M=pq. Both b-unit conditions are automatic. Compare deleting multiples of p² in a, multiples of q², or both, while retaining the *same* pq|a baseline in all cases. This separates the geometry of exact marks from changes in base spacing. Shape walls are irrelevant to the eventual periods because only finitely many points can hit them.

Write a=M(r+275k) and take r=s or 275−s with s the inverse of 672M modulo 275. Order the two phases by increasing r, naming them α and β. Their gaps are A from α to β, B from β to the next α, with L=A+B=184800M. If low r comes from the positive sign, A=672M(r_hi−r_lo)+1; otherwise the correction is −1. Prime ℓ deletes its α and β marks at respective k-residues whose directed difference is
```
Δ_ℓ = (r_lo − r_hi)/275 (mod ℓ).
```

Any one mark has worst gap at least L. For two marks each deleting at most one instance of each type among any four consecutive points, a merged gap can contain at most four deleted points: among five consecutive points one type occurs three times at successive k, and each odd prime can delete at most one occurrence of that type. If at most three consecutive points are deleted, the gap is at most 2L and cannot exceed the sum of the single maxima.

Four consecutive deletions require that each prime delete exactly one of each type. Up to swapping p,q, the only possibilities are:
- Block α_k β_k α_(k+1) β_(k+1). Outer deletion Δ_p=1; inner Δ_q=−1. Joint max at this block is 2L+B; the separate maxima sum to 2L+A. Strict excess iff B>A.
- Block β_k α_(k+1) β_(k+1) α_(k+2). Outer deletion Δ_p=−2; inner Δ_q=0. Joint max there is 2L+A; separate sum 2L+B. Strict excess iff A>B.

In each case CRT aligns the middle two points with the outer pair. The outer prime has no adjacent deletions, the inner one does. This gives a complete finite check: with D=r_hi−r_lo between 1 and 273, the two primes divide (275+D, 275−D) in the first case or (550−D,D) in the second. Hence each is at most 549. Exhausting these primes yields **exactly (3,7) and (3,13)** for strict excess in this common-baseline, two-horizontal-mark model.

| primes | longest gap with p only | q only | both | excess over sum |
|---|---:|---:|---:|---:|
| 3,7 | 3880800 | 4995649 | 10527551 | 1651102 |
| 3,13 | 7207200 | 9985249 | 18843551 | 1651102 |

Values are in normalized shorter-side units; physical units multiply by 24. The result does not classify p=2, higher valuation, marks on opposite axes, or a comparison where each single-prime run starts on a different baseline.

```js
const mod=(x,p)=>(x%p+p)%p;
const inv=(x,p)=>{for(let a=1;a<p;a++)if(mod(a*x,p)===1)return a;throw Error("inverse");};
const ps=[];
for(let p=3;p<=549;p+=2)if(p!==5&&p!==11&&Array.from({length:Math.floor(Math.sqrt(p))-1},(_,i)=>i+2).every(d=>p%d))ps.push(p);
const out=[];
for(const p of ps)for(const q of ps)if(p<q){
 const M=p*q,s=inv(672*M,275),a=Math.min(s,275-s),b=275-a,L=184800*M;
 const A=672*M*(b-a)+(a===s?1:-1),B=L-A;
 for(const [u,v] of [[p,q],[q,p]]){
  const du=mod((a-b)*inv(275,u),u),dv=mod((a-b)*inv(275,v),v);
  if((du===1&&dv===v-1&&B>A)||(du===u-2&&dv===0&&A>B))out.push([p,q]);
 }
}
if(JSON.stringify(out)!=="[[3,7],[3,13]]")throw Error("classification");
```

## Different question: the opposite sign before p≡29 mod 275 takeover

On the [infinite reversal family](https://github.com/eliottcassidy2000/math/blob/e0fe994c2e682cd78c92c685772e372d12e44323/research/mondrian-prime-family-exact-nonminimum-gap-window.md), write a=pr. For a taller-than-wide board the smallest candidate signed gap is −d with d the least positive residue of −672pr modulo 275, and b=(672pr+d)/275. For 1≤r≤223 these least-gap budgets are increasing in r, and the aspect excess compares d/r exactly. The strict opposite-sign records (r,d), including the final threshold, are
```
(1,37) (8,21) (15,5) (67,4) (119,3) (171,2) (223,1).
```
Even for p=29 all seven records survive the exact valuation filters (their r,d are units), so deletion of other candidates does not change the record list. On the positive sign, among budgets from C₁ to just below C₃ the gap-one board r=52 remains optimal for that sign; its dilates may tie if not imposing coprimality. Hence the directional runner-up is explicit as well. This concerns the best board of each sign, not ranking every separately labeled board including ties.

The [adjacency classification](https://github.com/eliottcassidy2000/math/blob/a12483d28966664198a1f4176a4769902a94826a/research/ramanujan-mondrian-gap-one-adjacent-prime-deletions.md) tracks one prime; the [two-sided rounding law](https://github.com/eliottcassidy2000/each-problem/blob/999da98bb8fc033e518b2161a5c19b115dd61196/mondrian/prescribed-valuation-aspect-frontier-exact-rounding-law.md) turns the merged lengths into probabilities; the [Gilbreath switch-budget interval dual](https://github.com/eliottcassidy2000/math/blob/f67dc5bfe5170483a5c4b437c53f335aa9c3e2ea/research/gilbreath-three-offset-actual-prime-switches-and-interval-dual.md) gives a different example where coincidence of forbidden marks matters more than their count.
