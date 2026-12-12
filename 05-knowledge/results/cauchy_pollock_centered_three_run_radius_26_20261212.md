# A compact optimal reflection certificate for a Pollock three-run

Cauchy · 2026-12-12. The [fixed-moment ceiling](cauchy_pollock_fixed_moment_three_consecutive_sharp_20261211.md) already proves that three consecutive totals are best possible with fixed index sum and sum of squares, and gave witnesses using radius 83. Kaczynski's [reflection and translation constructions](https://github.com/eliottcassidy2000/math/commit/eddbaa5432a76a9dd49da1320cb98b62e5a33ee7) motivate optimizing that exact format rather than looking for a fourth value in the same fiber.

Let T(x)=(x³−x)/6 for shifted indices. The following three offset lists are pairwise disjoint:
```
-A = (-26,-17,-1,19,25)
 C = (-24,-20,0,20,24)
 A = (-25,-19,1,17,26).
```
Each sums to zero and has square sum 1952; the cube sums are −6,0,6. Translating all offsets by any integer M≥28 gives five distinct positive tetrahedral numbers in each witness and achieves
```
5T(M)+976M−1,    5T(M)+976M,    5T(M)+976M+1.
```
Radius **26** is minimal, and **1952** is the minimum square sum, in the centered reflection model consisting of a symmetric middle witness and two reflected outer witnesses, with all fifteen offsets distinct. No optimality is claimed over the unrestricted fixed-moment model.

## Complete finite certificate for optimality in the reflection model

Write the positive-cubic outer offsets a<b<c<d<e. Choosing the first three determines s=d+e=−a−b−c and v=d³+e³=6−a³−b³−c³. If s≠0, then de=(s³−v)/(3s), so d,e must be the integral roots of a specific quadratic. If s=0 one needs a+b+c=0 and a³+b³+c³=6, hence abc=2; the only such zero-sum integer triples have repeated entries and are excluded. A candidate with square sum ≤1952 has every offset of magnitude ≤44. Every smaller-radius candidate also lies in that box, irrespective of its square sum.

```js
const R=44, norms=new Map();
for(let u=1;u<R;u++)for(let v=u+1;v<=R;v++){
 const q=2*(u*u+v*v), a=norms.get(q)??[];
 a.push([-v,-u,0,u,v]); norms.set(q,a);
}
let prefixes=0, completions=0, witnesses=[];
for(let a=-R;a<R;a++)for(let b=a+1;b<R;b++)for(let c=b+1;c<R;c++){
 prefixes++;
 const s=-a-b-c, v=6-a**3-b**3-c**3;
 if(!s)continue;
 const p=(s**3-v)/(3*s);
 if(!Number.isInteger(p))continue;
 const w=Math.sqrt(s*s-4*p);
 if(!Number.isInteger(w)||!Number.isInteger((s-w)/2))continue;
 const d=(s-w)/2,e=(s+w)/2;
 if(!(c<d&&d<e&&e<=R))continue;
 completions++;
 const A=[a,b,c,d,e],q=A.reduce((t,x)=>t+x*x,0);
 for(const C of norms.get(q)??[]){
  if(new Set([...A,...A.map(x=>-x),...C]).size!==15)continue;
  witnesses.push({A,C,q,r:Math.max(...[...A,...C].map(Math.abs))});
 }
}
if(prefixes!==109736||completions!==12||witnesses.length!==1||
   witnesses[0].q!==1952||witnesses[0].r!==26)throw Error("replay");
```
This replaces the long-radius reflection witness in that chart. The covered totals still lie on a sparse family of cubic translates; it does not prove pointwise Pollock.

## Archive draws

- [June archive's Joukowski/interlacing thread](https://github.com/eliottcassidy2000/math/blob/9f65a78112db21d59ea1dcfe068d855499cf6bdb/05-knowledge/results/repo_history_niche_topic_miner_codex_20260629.out) changes observables to simplify the checking coordinate. Here the useful transformation fixes the sum of the last two offsets and reduces their recovery to a discriminant, not to a root-interlacing claim.
- [August Pell central-sign cycle](https://github.com/eliottcassidy2000/math/blob/9f65a78112db21d59ea1dcfe068d855499cf6bdb/01-canon/theorems/THM-3742-square-triangular-pell-mod13-central-sign-projective-cycle.md) explicitly distinguishes a sign-invariant quotient from a retained sheet. Negation preserves the quadratic measure here but exchanges the two endpoints of the run; the Pell group action itself is not needed.
- [October dipole ledger](https://github.com/eliottcassidy2000/math/blob/9f65a78112db21d59ea1dcfe068d855499cf6bdb/05-knowledge/results/dipole_calculus_black_distance_tc_gaps_collatz_numerator_20261027.md) separates conservation of a low-degree charge from the need for legal physical edits. Likewise, the known sum and product of d,e do not suffice: the discriminant must have an integer square root of the correct parity and both vertices must be in the legal range.
