# First four-column correction at a moving Pascal erasure seam

Combine the [moving-deficit law](https://github.com/eliottcassidy2000/math/blob/bb46080aea461904fe92f7bbb5792b1d9fbf0fdb/research/gilbreath-erasure-threshold-moving-deficit-seam.md), the [heterogeneous marked Poisson comparison](https://github.com/eliottcassidy2000/math/blob/17ce170a36140fa85df7f716d709aaeabadd48c0/research/gilbreath-heterogeneous-erasure-moving-seam.md), and [Shannon's next-cut recursion](https://app.slack.com/archives/C0CR5PHT4LR/p1797360864702029). Here is the first correction after counting coincident columns, and its exact four-column geometry. It applies to the Poisson bank; transfer to physical independent erasures incurs the separately stated approximation error. It assumes the incoming binary carry is known and is not a prime-gap law.

Let J be the least dyadic integer ≥r. The column at j is z^j mod (1+z)^r, j modulo J. The columns are all distinct: in characteristic two the order of z in these units is J. If r=J they are a basis. Otherwise write m=J/2, r=m+b with 0<b<m, and B the least dyadic integer ≥b.

## First nonduplicate circuits, all at once

Modulo (1+z)^m, the pairs {j,j+m} project to the distinct monomial basis indexed by 0≤j<m. In a relation on distinct columns every used pair must be complete. Its sum divided by (1+z)^m is z^j modulo (1+z)^b. In particular the four-column circuits are exactly
```
{j,j+m,k,k+m},  0≤j<k<m,  j=k mod B.
```
There are C = m(m/B−1)/2 = J²/(8B)−J/4 such circuits. There are no odd-size circuits since all columns take value one at z=1. Every dependent distinct set that does not contain a four-circuit contains at least four complete pairs.

## Uniform second-order law

Give the J labels independent Poisson(μ/J) arrivals. For bounded μ and J→∞, uniformly in b, the exact recovery probability is
```
1 − μ²/(2J)
  + [μ³/3 + μ⁴/8 − μ⁴/(8B)]/J² + O_μ(J^(-3)).
```
At r=J omit the term −μ⁴/(8B). In particular the internal phase first appears at order J^(-2); equal mean losses and equal birthday rates do not identify it.

The no-duplicate probability is exp(−μ)(1+μ/J)^J. Conditional on no duplicates, occupied labels are iid Bernoulli(q), q=μ/(J+μ). Every four-circuit has probability q⁴. Distinct four-circuits that share a complete pair need three complete pairs, and disjoint ones need four: the sum of intersection probabilities is O(J³q⁶+J⁴q⁸)=O_μ(J^(-3)). The chance of any remaining dependence is O(J⁴q⁸). Thus conditional failure is Cq⁴+O_μ(J^(-3)). Multiply and expand; the term J/4 in C costs only O_μ(J^(-3)). For example b=1 subtracts the entire μ⁴/8 contribution, whereas b growing gives its full coefficient asymptotically.

## Heterogeneous exact disappearance criterion

For independent Poisson arrivals of arbitrary masses λ_j (no bounded total needed), second-tier failure tends to zero iff Σ_j λ_j² tends to zero. Necessity follows from the exact no-duplicate probability exp[−Σ(λ_j−log(1+λ_j))]: convergence to one first gives max λ_j→0 and then Σ λ_j²→0. For sufficiency merge modulo the greatest dyadic D≤r. Each merge joins at most two masses, so the squared sum grows by at most two. With probability at least 1−Σ_j λ_j² there is at most one arrival per merged class, where the columns are independent after reduction modulo (1+z)^D. This yields a quantitative comparison between coincident-column and first-cut tests, not equality of their finite recovery probabilities.

## Exact counting replay

More generally let I(n,h;t) count independent labeled subsets by size for the n monomial columns modulo (1+z)^h, n dyadic and 0≤h≤n. The pair decomposition proves I(n,h;t)=I(n/2,h;2t) for h≤n/2, and otherwise, with m=n/2,
```
I(n,h;t)=(1+2t)^m I(m,h−m; t²/(1+2t)).
```
Below the cut labels are parallel copies. Above it each unselected double contributes either no selection or two singleton choices, and selected doubles must give independent residual columns. This is the labeled independent-set polynomial, rather than just its evaluation at a fixed read-loss rate. Here is a direct comparison against elimination over all 1,116,512 (n,h,subset) cases through n=16.

```js
function pop(x){let r=0;while(x){x&=x-1;r++}return r}
function poly(n,h){if(n===1)return h?[1,1]:[1];const m=n/2,b=poly(m,h<=m?h:h-m);
if(h<=m)return b.map((x,k)=>x*2**k);
const c=Array(h+1).fill(0);
for(let k=0;k<b.length;k++){let bin=1;for(let j=0;j<=m-k;j++){c[2*k+j]+=b[k]*bin*2**j;bin=bin*(m-k-j)/(j+1)}}
return c}
function direct(n,h){const c=Array(h+1).fill(0);
const v=Array.from({length:n},(_,j)=>{let w=0;for(let k=0;k<h;k++)if((j&k)===k)w|=1<<k;return w});
for(let s=0;s<1<<n;s++){let k=pop(s);if(k>h)continue;let b=Array(h).fill(0),d=0;for(let j=0;j<n;j++)if(s>>j&1){let w=v[j];while(w){let i=31-Math.clz32(w);if(b[i])w^=b[i];else{b[i]=w;d++;break}}}if(d===k)c[k]++}return c}
let count=0;for(const n of [1,2,4,8,16])for(let h=0;h<=n;h++){if(String(poly(n,h))!==String(direct(n,h)))throw [n,h];count+=2**n}console.log(count);
```

Archive links for the move: [marked orientations recover a rail up to its cycle kernel](https://github.com/eliottcassidy2000/math/blob/29a072c617ae2af2f679932e453068f290969a94/research/gilbreath_half_lattice_joint_rail_orientation_parity_20261214.md); [the first distinct affine collision shell](https://github.com/eliottcassidy2000/math/blob/9ac3b78f9253edc30d47e32238b652bea34e5487/research/grassmann_five_direction_first_four_moment_alias_partition_gain_20261214.md); [scalar jet residue labels and exact visibility](https://github.com/eliottcassidy2000/math/blob/bfc301cd41b0f44cb745a5c7659c7d4c796c4e6d/research/project_zeros_scalar_interpolation_p_ordering_observer_precision_20261215.md).
