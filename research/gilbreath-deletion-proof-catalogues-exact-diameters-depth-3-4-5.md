# Exact deletion-proof Gilbreath catalogue diameters at depths 3, 4 and 5

The [exponential-base barrier](https://github.com/eliottcassidy2000/math/blob/d538ec6bb2fa55d37bed1590c919a15653df53e3/research/gilbreath-subsequence-template-diameter-and-mixed-orientation-barrier.md) gives the right growth base for an all-up template. The prefactor and the initial exceptional case can be pinned exactly. A catalogue of K distinct integers is admissible here if **every ordered (d+1)-subset** has all positive signed forward differences through order d. Equivalently, after the positive gap row, every comparison in the absolute-difference triangle is increasing. Reflect the catalogue for the all-down version.

| Depth d | Minimum for K=d+1 | Minimum for K≥d+2 |
| --- | --- | --- |
| 3 | 7 | 1+2·3^(K−3) |
| 4 | 15 | (13+44·4^(K−5))/3 |
| 5 | 31 | 11+52·5^(K−6) |

For example, seven labels at depth five need diameter **271**, not the 729 of translated powers of three nor the 15,624 of translated powers of five. These are catalogue diameters; the actual selected consecutive-prime block may be much shorter, and this has no consequence for the anchored edge at prime 2.

## General lower bound, with exact small-depth corrections

Translate so x_0=0. Let δ_j be the j-th signed forward difference at the start of the first d+1 labels, so δ_j≥1 for 1≤j≤d. Newton gives (x_i=\sum_j\binom{i}{j}\delta_j) on this initial block. At K=d+1, this immediately gives the sharp (2^d-1) with all δ_j=1.

Fix the first d−1 labels as the early face of the test and use x_i,x_(i+1) as the last two, i≥d−1. Its top positivity is
```
x_(i+1) ≥ d x_i − C + 1,
C = sum_(j=2)^d (−1)^j binom(d,j) x_(d−j).
```
Writing increments rather than positions, the smallest possible first increment under this constraint is
```
(d−1)x_(d−1)−C+1
 = 1 + sum_(j=1)^(d−1) binom(d−1,j−1) δ_j ≥ 2^(d−1).
```
Iteration gives, at every depth, the explicit diameter lower bound
```
2^(d−1) − 1 + 2^(d−1) (d^(K−d)−1)/(d−1).
```
This is already exact at depth three. The extra constraints at depths four and five arise because *one more label lets you check an earlier deletion pattern*. In the following, any displayed short tuple is extended by appending unused later labels; it therefore appears as an initial window of a tested subset.

At depth four with K≥6, write a=x_1, b=x_2, c=x_3, z=x_4. The tuples (0,1,2), (0,1,2,3) and (0,1,3,4), written as indices, give
```
a≥1, b≥2a+1, c≥3b−3a+1, z≥3c−3a+1≥9b−12a+4.
```
Now use the order-four recurrence from z onwards, with C=6b−4a. Put T=4^(K−5), H=(T−1)/3. Its terminal lower bound is `T(9b−12a+4)−H(6b−4a−1)`. The coefficient of b is positive; substitute b≥2a+1. The resulting coefficient of a is 6T−8H>0, so a≥1 finishes the bound. The extremal prefix is (0,1,3,7,19).

At depth five with K≥7 keep the same four inequalities and let v=x_5. The order-four check on indices (0,1,2,4,5) gives `v≥4z−6b+4a+1≥12c−8a−6b+5`. The order-five recurrence from v onwards has C=10c−10b+5a. Put T=5^(K−6), H=(T−1)/4. Substitute (c\ge3b-3a+1) into `T(12c−8a−6b+5)−H(10c−10b+5a−1)`; its c coefficient is 12T−10H>0. The new b coefficient is 30T−20H>0, and after using b≥2a+1 the a coefficient is 16T−15H>0. So the optimal prefix is (0,1,3,7,19,63).

## The proposed tails really work against every deletion

For depth three start with (0,1,3) and continue by x→3x−2. For depth four start with (0,1,3,7,19) and continue by x→4x−13. For depth five start with (0,1,3,7,19,63) and continue by x→5x−44. Use the special Newton catalogue 2^i−1 when K=d+1.

For these infinite catalogues all gaps increase, and the minimum top-binomial contribution from the early labels, with the final two indices fixed, is realized by their earliest possible prefix. At order three, (3x_j-x_i\ge3x_1): replace i by j−1 and use the increasing gaps to see that (3x_j-x_{j-1}) increases with j. At order four, (6x_k-4x_j+x_i\ge6x_2-4x_1): take i=0 and j=k−1, then use the increasing gaps to see the result increases with k. At order five,
`10x_l−10x_k+5x_j−x_i ≥ 10(x_3−x_2)+5x_1`, by the increasing gaps and the same two-term monotonicity. Thus it suffices to check the adjacent-final-label recurrences with offsets 2, 13 and 44, as well as x_(i+1)>2x_i for the triples. Each prescribed tail satisfies its own recurrence and the weaker lower-order ones; its finite prefix checks are explicit above. Hence all selected signed differences are positive and the lower bounds are attained.

The [Smith clock archive](https://github.com/eliottcassidy2000/math/blob/a0d56c5607ce0fe302f6ffdbf00736310b995c67/05-knowledge/results/affine_smith_binary_balanced_word_exact_defect_optimizer_20261210.md) prompted retaining the integer initial segment rather than only the asymptotic rate; [Ferrers steering](https://github.com/eliottcassidy2000/math/blob/4cf586caeecb152ab664f2cef32b481cafa2d6f2/research/collatz-ferrers-shuffle-residue-steering-and-exact-cosets.md) prompted separating finite overhead from slope; and the [source-fixed divisor/switch atlas](https://github.com/eliottcassidy2000/math/blob/2ea0220b4d248e855358a60af07ecea3489bceb8/05-knowledge/results/session66_root27_aliquot_graph_interfaces_20261026/README.md) prompted the named early-face test. No historical analogy is used as a proof premise.

```js
function make(d,K){
 if(K===d+1)return Array.from({length:K},(_,i)=>(1n<<BigInt(i))-1n);
 let x=d===3?[0n,1n,3n]:d===4?[0n,1n,3n,7n,19n]:[0n,1n,3n,7n,19n,63n];
 let c={3:2n,4:13n,5:44n}[d];while(x.length<K)x.push(BigInt(d)*x.at(-1)-c);return x;}
let checks=0;
for (let d=3;d<=5;d++)for(let K=d+1;K<=17;K++){
 let a=make(d,K);
 function rec(i,p){if(p.length===d+1){let s=p.map(j=>a[j]);while(s.length>1){s=s.slice(1).map((v,j)=>v-s[j]);if(s.some(x=>x<=0n))throw Error([d,K,p,s].join());}checks++;return;}
 for(let j=i;j<=K-(d+1-p.length);j++)rec(j+1,[...p,j]);}
 rec(0,[]);
}
const view=[3,4,5].map(d=>Array.from({length:5},(_,i)=>make(d,d+1+i).at(-1).toString()));

if(checks!==58956||view.map(a=>a.join()).join("|")!=="7,19,55,163,487|15,63,239,943,3759|31,271,1311,6511,32511")throw Error("catalogue check");
```
