# Infinitely many exact prime prefixes admit unbounded terminal prime replacements with the same mod-four cone

This strengthens [the finite compatible-cone lifts](https://github.com/eliottcassidy2000/math/blob/e38e34eaf2f3a4ac2940c44a8131916693dc969d/research/gilbreath_full_wall_horizon_rank_and_pascal_delay_20261214.md) by fixing the first gap **exactly** at 1, keeping every earlier consecutive prime, and changing only the final prime, which remains prime. It does **not** keep consecutiveness at the final link. That is the arithmetic requirement carrying the missing height information.

## Exact last-site dichotomy

Index the full prime gaps g_i=p_(i+1)−p_i from g_0=1. Fix g_0,...,g_(n−1), and replace the new gap g_n by z, even and congruent to g_n mod 4. Let d_0,...,d_(n−1) be the right-edge heights of the old triangle, in forward order. Its apex W=d_(n−1) is odd; all preceding d's are even. The new diagonal is successive folding of z against these d's. Denote its penultimate (even) value by U(z) and its final value by V(z)=|U(z)−W|. All old entries stay put. Every new diagonal entry except the apex has the same residue mod 4 as its actual-prime entry: subtracting two even numbers and then taking absolute value does not change the signed result modulo 4. Also at most one final comparison is at issue: U(z) is even and W odd, so no tie is possible.

There are exactly two cases for preserving the **entire** lower chart:

* If U(g_n)>W, preserve it exactly when U(z)>W. The apex class is then U(g_n)−W mod 4. For z>sum d_i, every subtraction is forward and V(z)=z−sum d_i. No finite upper bound survives the preserved chart.
* If U(g_n)<W, preserve it exactly when U(z)<W. Reversing the final sign gives the other odd class, so it cannot be hidden mod 4. In this case V(z)≤W and z<W+sum_{i<n−1}d_i, since every fold |u−d|≥u−d. The permitted set of positive z is finite. In particular if W=1 the only permitted penultimate height is 0, and V(z)=1.

The same classification holds when z is further restricted to any congruence class z=g_n mod M, M a multiple of 4. In the unbounded case the actual last prime p_(n+1) can be replaced by arbitrarily large primes congruent to it mod M whenever it is coprime to M, by Dirichlet's theorem. In particular arbitrary fixed dyadic precision of the input prime labels can be retained. This is not a claim of preserving the whole cone at those higher precisions.

## The unbounded case occurs infinitely often at actual prime endpoints

If all sufficiently late final comparisons were decreasing, the odd positive true wall would be nonincreasing and the even amount U at each step would eventually be zero. Its halves modulo two are the successive binomial transforms of the initial interior half-gap parities b_i=(g_i/2) mod 2 (i>=1). A finite-support transform would make b globally periodic with period a power of two: invert the binary Pascal transform (it is an involution), then use Lucas parity once the period exceeds the last nonzero transform index. This is impossible: [Shiu's theorem on strings of congruent primes](https://academic.oup.com/jlms/article-abstract/61/2/359/870705) supplies arbitrarily long zero runs in b, whereas b begins with 1. A periodic sequence with a nonzero term cannot have zero runs longer than its period. Thus infinitely many actual prime-prefix lengths have an unbounded terminal replacement ray. This proof does not assume Gilbreath or even that the wall is always 1 mod 4.

## Small prime-endpoint replay

The actual packet 2,3,5,7,11,13,17 has top gaps (1,2,2,4,2,4) and apex 1. Fix the entire consecutive prefix through 13 and replace 17 by 41, still prime and still 1 mod 8. The top gaps become (1,2,2,4,2,28). The old right edge is (2,2,0,2,1), with sum 7, so the new apex is 21, even modulo 8 distinct from 1. The complete paired residue chart mod 4 is
```
122020 / 10222 / 1200 / 120 / 12 / 1
```
and every earlier complete row prefix is literally shared. The intervening primes from 13 to 41 are omitted only at the final link. Consequently a height control rule seeing actual consecutive history, actual endpoint primality, any fixed congruence bank off the endpoint, and the entire mod-four diagram of the proposed completion still needs a quantitative way to enforce the *next* prime, not merely a prime.

```js
function tail(prefix,z){
 let r=prefix.slice(),D=[];
 while(r.length){D.push(r.at(-1));r=r.slice(1).map((x,i)=>Math.abs(x-r[i]));}
 const sum=D.reduce((a,x)=>a+x,0);
 return {D,sum,W:D.at(-1),fold:D.reduce((a,x)=>Math.abs(a-x),z)};
}
function chart(x){const c=[];while(x.length){c.push(x.map(z=>z%4).join(''));x=x.slice(1).map((z,i)=>Math.abs(z-x[i]));}return c.join('/');}

const g=[1,2,2,4,2,4], replacement=[1,2,2,4,2,28];
if(chart(g)!==chart(replacement)||tail(g.slice(0,5),4).fold!==1||tail(g.slice(0,5),28).fold!==21||tail(g.slice(0,5),28).sum!==7)throw Error("fixture");
```
