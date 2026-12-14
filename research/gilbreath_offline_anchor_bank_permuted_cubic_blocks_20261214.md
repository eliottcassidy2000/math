# A permuted cubic schedule and a two-sided anchor-saving bracket

The [small-center schedule](https://github.com/eliottcassidy2000/math/blob/26cc10faa9627b7c43eb9b92ad57c9c4b3d824c4/research/gilbreath_offline_anchor_bank_small_centers_three_quarters_cubic_saving_20261214.md) permits withholding any fixed fraction α<3/4 of the cubic-scale primes. A certified block rearrangement improves this to the following threshold:
```
alpha < (576/1330)^(1/3) = 0.75658...
```
Consequently the liminf cubic saving coefficient is at least 0.50438..., while the [weighted incidence bound](gilbreath_anchor_bank_weighted_cubic_lower_bound_20261214.md) gives a limsup at most 0.56096.... This is the **universal offline proper-GCD** model with distinct incidence words; it is not the late-corridor matching model with no separation constraint.

## Certified rearrangement

Use a number s of withheld primes divisible by 48, with s/h→α and h the eligible prime count below X^(1/3). As before the next s primes are repeated centers and the following 2s are leaves. Partition indices of the withheld, center, and paired-leaf lists into 24 equal consecutive blocks (each leaf block contains twice as many primes). Arrange withheld largest first. In block j choose center block P[j] and paired-leaf block Q[j], with the two permutations in the replay. Within each block the center and leaf lists increase, and adjacent centers are crossed as before so that a newly attached prime meets distinct center supports. Block length s/24 is even; crossing changes an index by at most one. Thus all old and new code words stay distinct.

In normalized local coordinate v∈[0,1], by uniform fixed-scale prime-counting and the O(1) slot change, the product of the three factors divided by X is at most
```
alpha^3 (24-j-v)(24+P[j]+v)(48+2Q[j]+2v)/24^3 + o(1).
```
The maximum of the cubic factor on the whole block list is bounded above by 1330/576 by the integer-only replay. Divide v into 16 intervals. On each small interval use the four coefficients of the cubic in Bernstein form: its value is a convex combination of those four coefficients, so their maximum is an upper bound. The largest certificate coefficient is 392232960 / 169869312 = 1330/576. All rows therefore meet the cap if α is strictly below the threshold. The unchanged rows are just products of two small primes and all incidence arguments are identical to the small-center scheme. The calculation is a certified construction and does not claim global optimization of the product profile.

```js
const P=[1,0,2,4,3,10,5,6,7,8,9,11,12,15,14,13,16,22,18,17,21,20,19,23];
const Q=[1,4,3,2,5,0,6,7,8,9,10,11,12,13,17,16,15,23,19,18,22,14,21,20];
const n=P.length,L=16;
if(new Set(P).size!==n||new Set(Q).size!==n||P.concat(Q).some(x=>x<0||x>=n))throw Error("permutation");
let max=0;
for(let j=0;j<n;j++)for(let h=0;h<L;h++){
 const a=(n-j)*L-h,b=(n+P[j])*L+h,c=(2*n+2*Q[j])*L+2*h;
 const A=a*b*c,B=-b*c+a*c+2*a*b,C=2*a-c-2*b,D=-2;
 max=Math.max(max,3*A,3*A+B,3*A+2*B+C,3*(A+B+C+D));
}
const den=3*(n*L)**3;
if(max!==392232960||max*576!==1330*den)throw Error("bound");
console.log({max,den,alpha:(den/max)**(1/3),saving:(2/3)*(den/max)**(1/3)});
```
