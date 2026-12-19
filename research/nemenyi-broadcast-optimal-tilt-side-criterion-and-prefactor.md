# A side-field criterion and a convergent prefactor for the strongest possible broadcast tilt

The [positive-correlation gluing construction](https://github.com/eliottcassidy2000/math/blob/03ecfc0358021a6ef6c821fc8805256d955180a5/research/shannon-broadcast-attainable-interior-optimal-tilts.md) builds a favorable named spine from disjoint side fields. The [negative-correlation counterexample](https://github.com/eliottcassidy2000/math/blob/cc683c78fe67c864f3579df91689c3ee050db9aa/research/euler-negative-broadcast-physical-tilts-do-not-glue.md) shows that the location of the free optimum inside the full-field interval is not the right criterion in both signs. The criterion below uses the **side field** instead and proves a quantitative convergence statement when it lies strictly inside the allowable interval.

Take a homogeneous d-ary depth-n tree with strictly positive transitions (1−p,p),(q,1−q), integer d≥2, and 1−p−q≠0. Let
```
φ(x)=log((q+(1−q)e^x)/(1−p+p e^x)),
ρ=max |φ′| ∈ (0,1), x*= unique maximizer of |φ′|,
e*=x*−φ(x*).
```
Fix a named target and consider any feasible history of exact prior leaf reads leaving that target unread. Let u₀=0 and u_h=e_h+φ(u_(h−1)) for the spine field at h levels above the target. The TV difference between the next leaf's conditional laws under the two root states is ∏_(h=0)^(n−1)|φ′(u_h)|. Off-spine evidence at the root is irrelevant after fixing the root. Write W_n for the maximum of that product over all histories, with no budget constraint other than the target being unread.

## Necessary and sufficient side condition

Set I₀=[−∞,+∞] and I_h=d φ(I_(h−1)), where the endpoints are put in increasing order. These compact intervals after the first step are nested by inclusion. Their endpoints are attained as full-boundary assignments: all children choose the extremal fields that maximize or minimize φ, which reverses the choices when the channel is negatively correlated. A missing read is not an endpoint obstruction: an unobserved leaf has field zero inside I₀ and induction confines each subsequent partial field to I_h. Let I∞ be the intersection and
```
E_h=(d−1) φ(I_(h−1)),    E∞=intersection of E_h.
```
These are side-field ranges, not downstream spine-field ranges. The following dichotomy concerns attainment of the free rate:
- If **e*∈E∞**, then W_n=Θ(ρ^n), even for negative correlation and at an endpoint.
- If **e*∉E∞**, then limsup W_n^(1/n)<ρ. No formula for the smaller rate is claimed here.

For sufficiency, use the full-boundary mesh: each leaf flip in the side forest changes the log-likelihood by at most 2ρ^h/δ, where δ is the smallest transition probability. This follows from the conditioned one-leaf contraction along its h edges and the Lipschitz bound 1/δ for log on the range of the final predictive bit. The extremal assignments in the homogeneous forest are reached by turning all leaves from one sign to the other in the correct order; each leaf has the same signed influence since all paths have length h. The walk fills the interval between endpoints to that mesh. Choose e_h within O(ρ^h) of e* and glue across the disjoint forests. The contraction of φ gives u_h−x*=O((h+1)ρ^h). The series of log losses log(ρ/|φ′(u_h)|) converges, giving the claimed constant-factor lower bound.

For necessity, there is an η>0 such that whenever both |u_h−x*| and |u_(h−1)−x*| are at most η, the required side value u_h−φ(u_(h−1)) is strictly outside E_h for all sufficiently large h. This follows from continuity and the positive distance from e* to the limiting compact interval. Thus at least one field in every disjoint pair of sufficiently high levels lies outside an η-neighborhood of the unique derivative maximizer. On the common compact interval of realizable fields, this costs a fixed factor <1 in each pair. Finitely many initial levels cannot remove the resulting strict exponential gap.

For a positive channel, the limiting interval satisfies I∞=d φ(I∞) with matched endpoints. Then e*=x*−φ(x*) lies in E∞ exactly when x* lies in I∞, since x−φ(x) is strictly increasing. For negative correlation the endpoint matching reverses; using I∞ alone is not equivalent.

## The normalized optimum converges geometrically in the interior

Assume e* lies strictly inside E∞. Define A_n=W_n/ρ^n. Every height group of side assignments is available independently of all other groups. Hence every finite product extends as a feasible suffix of a taller spine without modifying its previous controls; maximizing a longer product of factors ≤1 gives A_(n+1)≤A_n. The sufficiency argument above gives A_n≥a>0 uniformly. Thus A_n decreases to A∞>0.

There is a constant C(p,q,d) such that **0≤A_n−A∞≤Cρ^(2n)**. To prove it, choose a sufficiently small neighborhood J of x* so that x*−φ(u) lies in E∞ whenever u∈J. Among the n factors in any optimizing height-n spine, at most a constant M can lie outside J: each outside J loses at least one fixed multiplicative factor, while the entire normalized product is at least a. Choose a good field u_j in its final M+1 levels, so j≥n−M−1. Preserve the optimizing history through u_j. Thereafter choose each side field to approximate x*−φ(u_(h−1)) directly to O(ρ^h), using the mesh. This puts u_h at distance O(ρ^h) from x* for each h>j and stays in J once n is large enough. At x*, the function log |φ′| has zero derivative; its loss is therefore O(ρ^(2h)), and the total normalized loss beyond j is O(ρ^(2j)). The retained product is no smaller than A_n, since the deleted factors were at most 1. The extension lower-bounds A∞ by A_n times 1−O(ρ^(2j)); absorb the fixed M into C. Smaller n only enlarges C.

In the binary discriminant example p=1/16,q=9/16, λ²=4pq. The limiting positive-side total field is log 9, the other endpoint is zero, and x*=log√(135/7) is strictly interior. Thus the optimized TV is (A∞+O(ρ^(2n)))ρ^n with ρ=(√105−3)/(√105+3)≈0.547066. This is exponentially larger than the unanimous boundary's [critical 2^−n/n²](https://github.com/eliottcassidy2000/math/blob/5f6020a93e412c26f450c91761c4e97780facb2d/research/hadamard-broadcast-critical-extreme-punctured-boundary.md) on the same asymmetric side. The two calculations optimize different things: unanimity supplies an endpoint, not the best interior field.

The numerical illustration enumerates all independent side histories up to depth five via unordered binary children, allowing each leaf observed zero, observed one, or unobserved. Approximate normalized maxima are 0.6854754, 0.6598893, 0.6560355, 0.6560335, 0.6560330. These values are not the proof of convergence or a certified decimal for A∞.
```js
const p=1/16,q=9/16,f=x=>x===Infinity?Math.log((1-q)/p):x===-Infinity?Math.log(q/(1-p)):Math.log((q+(1-q)*Math.exp(x))/(1-p+p*Math.exp(x))),g=x=>(1-p-q)*Math.exp(x)/((q+(1-q)*Math.exp(x))*(1-p+p*Math.exp(x))),rho=(Math.sqrt(105)-3)/(Math.sqrt(105)+3);
let e=[-Infinity,0,Infinity], states=[[0,1]],ans=[];for(let h=1;h<=5;h++){let best=0;for(const [u,v] of states)best=Math.max(best,v*g(u)/rho);ans.push(best);if(h<5){let F=e.map(f);states=states.flatMap(([u,v])=>F.map(x=>[x+f(u),v*g(u)/rho]));e=F.flatMap((x,i)=>F.slice(i).map(y=>x+y));}}
console.log(rho,ans);
```

The [marked-fork placement model](https://github.com/eliottcassidy2000/abstract-structures/blob/361b6a77cdb96d49084527b5a0dddaa008d1c78b/abstract-concepts/marked-forks-and-unconditioned-path-stretches.md) relaxes each marked gap independently. The side-field test says exactly when this relaxation can have the right **unlimited-read worst-history exponent**, and the prefactor estimate controls the remaining finite cutoff. This does not imply a high-probability reconstruction strategy or an adaptive sampling threshold.
