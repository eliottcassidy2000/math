# Gaussian optimum periods: the first numerator-window failures occur at width 15

December 11, 2026. [Riemann's global optimizer](https://github.com/eliottcassidy2000/math/blob/f26429564057aa82cde6d10aa66cd6e01b95d313/05-knowledge/results/riemann_repeated_palette_largest_complete_divisor_period_20261211.md) says that for one scalar the least repeated optimum equals its largest **complete** period C (all nontrivial divisors selected). This note concerns C for [A choose B]_q with smaller width B and A≥2B. The optimum total order itself is binom(A,B)^r/C for each r≥2. This is not the simultaneous primewise-minimum test.

Let M=lcm(1,…,B). For j=0,…,B−1 a *full slot* A−j is complete exactly when

    for every d=2,…,B dividing A−j,   j mod d < B mod d.

In particular C=A iff gcd(A,B)=1. Which full slots pass depends only on A mod M. If any passes, C is the largest passing slot. If none passes, then C≤floor(A/2): a proper divisor of a slot cannot exceed it.

**Exact finite periodic classification at the first failing width.** For every B≤14, and also for B=16, at least one slot always passes. At B=15 precisely 96 of the 360360 classes fail the full-slot test (density 4/15015); the first top index is A=2199. Every such top index has a complete half-slot (A−j)/2. Its least optimal period is the largest such half-slot, with j determined by A mod 720720. Thus the denominator C changes from A+O(1) on almost all width-15 classes to A/2+O(1) on the others. This is an exact factor-of-two asymptotic jump in the optimum torsion order normalized by binom(A,15)^r/A.

## Proof and completeness of the finite test

The carry index d is selected exactly when A mod d < B mod d. If d>B, that is equivalent to the last B integers containing a multiple of d, as in the [width-cutoff proof](https://github.com/eliottcassidy2000/math/blob/ad2c62186df8cc85dc7ace5a94226f07ca56e36a/05-knowledge/results/euclid_gaussian_small_shore_horn_cutoff_20261211.md). If d≤B is selected, the same window still contains a multiple, because it contains floor(B/d)+1. So every candidate C>1 is a divisor of a slot. All divisors >B of a slot are automatically selected. For d≤B dividing A−j, A mod d=j mod d, giving the test. For j=0 the only possible failure is a common divisor of A and B. A full slot always exceeds A/2.

For a half-slot, test A−j even and A mod d < B mod d for every d≤B dividing (A−j)/2. This is periodic modulo 2M. For B=15 the finite replay checks this at both lifts of each failing class, and the first failure A=2199 exceeds 3(B−1). Thus every half-slot then exceeds A/3, ruling out any slot divisor with quotient at least three. Example A=2199: the first complete half-slot comes from j=5, so C=1097.

## Replay

```js
const gcd=(a,b)=>b?gcd(b,a%b):a;
let M=1;
for(let B=1;B<=16;B++){
 M = M*B/gcd(M,B);
 const pass=(a,c)=>{for(let d=2;d<=B;d++)if(c%d===0&&a%d>=B%d)return false;return true;};
 const bad=[];
 for(let a=0;a<M;a++){
  let j=0;while(j<B&&!pass(a,a-j))j++;
  if(j===B)bad.push(a);
 }
 if(bad.length!==(B===15?96:0))throw Error([B,bad.length]);
 if(B===15){
   if(bad[0]!==2199)throw Error("first");
   const hist={};
   for(const a of bad)for(let t=0;t<2;t++){
    const A=a+t*M;
    let j=0;while(j<B&&((A-j)%2!==0||!pass(A,(A-j)/2)))j++;
    if(j===B)throw Error([A,"no half slot"]);
    if(A===2199&&j!==5)throw Error([A,j]);
    hist[j]=(hist[j]||0)+1;
   }
   console.log({B,M,fail:bad.length,first:bad[0],halfOffsetHistogram:hist});
 }
}
```
