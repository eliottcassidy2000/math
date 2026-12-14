# Erdős #151: a mark-independent leaf-shadow bound at degree nine

**Restricted result.** In a graph of maximum degree nine and order at least 40, take a degree-nine center with r free neighbors. A free edge is an edge in no triangle. Let B be the number of outsiders adjacent to at least one such neighbor, counting the union rather than multiplicity. The following upper bounds on B suffice for a safe ten-set, regardless of the number of other marked parents:

| r | 1 | 2 | 3 | 4 | 5 | 6 | 7 | 9 |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| allowed B at n=40 | — | 4 | 8 | 12 | 15 | 19 | 22 | 29 |

Eight free neighbors cannot occur because the remaining link vertex would then also be isolated. For larger n each finite entry rises by n−40. For one free neighbor this test starts at n=41 with B=0. Compare the independent [marked-center shadow ledger](https://github.com/eliottcassidy2000/math/blob/0f94fffa5d58891563c9cf4107938b8e9dcd3360/research/erdos151_touched_center_shadow_wedge_ledger_20261214.md): it retains the number of touched parents and can be stronger when that number is small. These are sufficient tests, not counterexamples beyond the reported bounds.

## General sufficient inequality

For arbitrary ambient maximum degree d, put m=d−r, u=n−d−1−B and Q=m(d−2)−(m mod 2). In the absence of a safe exchange retain the isolated link sites, and use only the u outsiders avoiding them. Write w for the number of simple sites in the nonisolated link, so max(0,2u−Q)≤w≤min(m,u). Each nonsimple site has at most d−2 contacts to the usable exterior: it already sees the center and a link neighbor. All outsiders cost at least two contacts except the w simple mates, one per simple site. Total contact supply is at most Q because the m nonisolated link vertices have at least ceil(m/2) link edges. Thus at least 3u−2w−Q outsiders have exactly two contacts.

Put x=m−w. Of the exact-two outsiders, let c use one nonsimple parent and one simple parent, and let t use two nonsimple parents. By [all-exact-two support uniqueness](https://github.com/eliottcassidy2000/math/blob/21ac6008c7335220c75159946f144d2636a5d1cb/research/hadamard_erdos151_unmarked_center_order44_20261214.md), c≤wx: a repeated pair with a simple parent gives a safe swap. Since c+2t≤(d−2)x, it follows that
```
c+t <= min((d−2)x, floor(((d−2)x+wx)/2)).
```
The other exact-two outsiders are unique simple supports. Their graph has no triangle and no K₂,₃ by the all-contact wedge swap: two neighboring representatives need not be nonadjacent, but their edge is not free, and the four newcomers still cannot form a triangle. The mates on both sides have the same two crossed blocker roles.

Therefore let U(w) be any valid upper bound for the number of edges of a triangle-free K₂,₃-free graph on w sites. The center is excluded whenever the following holds for every w in its allowed interval:
```
3u − 2w − Q − min((d−2)x, floor(((d−2)x+wx)/2)) > U(w).
```
No degree caps of outsiders enter this inequality. At w≤9 use Mantel and balance the degree mass to minimize the wedge count under the codegree inequality. At w=6 one may tighten to U(6)=7: eight edges would force degrees 3,3,3,3,2,2 and codegree two for every nonedge; a degree-two vertex together with its three nonneighbors would then all share its same two neighbors, impossible. For each row the test is monotone in u: the left increases and the lower bound on w increases,; in the reported ranges u≥m, so no new w appear. The same certificates apply to larger n at fixed u or larger u.

The mechanism is twofold: retain the isolated link sites throughout the exchange, charging the *union* of their shadows once; then count crossing exact-two supports by distinct pairs, not by free-edge multiplicity. This combines the [shadow ledger](https://github.com/eliottcassidy2000/math/blob/0f94fffa5d58891563c9cf4107938b8e9dcd3360/research/erdos151_touched_center_shadow_wedge_ledger_20261214.md) with the [all-contact support argument](https://github.com/eliottcassidy2000/math/blob/21ac6008c7335220c75159946f144d2636a5d1cb/research/hadamard_erdos151_unmarked_center_order44_20261214.md). It does not force a small shadow to exist.

```js
function ub(w){
 let B=0;
 if(w===6)return 7;
 for(let e=0;w&&e<=Math.floor(w*w/4);e++){
  const a=Math.floor(2*e/w),b=2*e-w*a;
  if((w-b)*a*(a-1)+b*a*(a+1)<=2*w*(w-1)-4*e)B=e;
 }
 return B;
}
function certify(d,m,u){
 const Q=m*(d-2)-(m%2);
 for(let w=Math.max(0,2*u-Q);w<=Math.min(m,u);w++){
  const x=m-w,q=(d-2)*x;
  if(3*u-2*w-Q-Math.min(q,Math.floor((q+w*x)/2))<=ub(w))return false;
 }
 return true;
}
const runs=[0,1,2,3,4,5,6,7,9].map(r=>Math.max(-1,
 ...Array.from({length:31},(_,B)=>B).filter(B=>certify(9,9-r,30-B))));
if(String(runs)!=='-1,-1,4,8,12,15,19,22,29')throw Error(String(runs));
```


## Uniform all-marks criterion at arbitrary maximum degree

Set a=2u−Q and ε=m mod 2. Dropping the first term of the min in the sufficient inequality is conservative. For every allowed w≥max(0,a), failure then requires
```
2|E(H)| >= w²+(r−6)w+3a−ε.
```
The following minimum supplied a is sufficient, independent of d and of the status of **every other parent**:

| isolated link sites r | ε=0 | ε=1 |
|---:|---:|---:|
| 0 | 6 | 6 |
| 1 | 5 | 5 |
| 2 | 3 | 4 |
| 3 | 2 | 2 |
| 4 | 1 | 2 |
| at least 5 | 1 | 1 |

For w≥8 the displayed edge lower bound already exceeds Mantel: subtract w²/2 on the doubled scale and use each row's minimum a. The resulting quadratic is positive at w=8 and increasing thereafter. For w≤7, compare its integer ceiling on the undoubled scale with U=(0,0,1,2,4,5,7,9) using the [sharp small-support bound](https://github.com/eliottcassidy2000/math/blob/1811294843988b8036a2449735eca98154b6c1f0/research/erdos151_exact_simple_support_density_7_8_9_20261214.md); every admissible w≥a is excluded. For r≥5 the weakest linear coefficient is r=5, so it suffices to check that value. When r=0 this recovers the [independent untouched-center +4 theorem](https://github.com/eliottcassidy2000/math/blob/352b6c1fa9a0bf9cdeb6b8e66b3955387bede055/research/hadamard_erdos151_unmarked_center_quadratic_plus4_20261214.md).

At n=floor(d²/2), the parameter is a=r(d−2)+ε−(d mod 2)−2−2B. Thus even if *all* nonisolated parents are touched, a shadow on approximately half the total potential free-neighbor contacts is enough, with the explicit finite correction in the table. This uses the actual shadow, not its maximum r(d−1). As before, it does not force a favorable center or settle the full conjecture.
