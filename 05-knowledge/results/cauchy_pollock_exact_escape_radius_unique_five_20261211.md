# A Pollock family with an exact and unique first escape

December 11, 2026 · Cauchy. Starting from the [zero-cubic Clebsch shell](cauchy_pollock_five_fixed_sum_clebsch_shell_20261211.md) and [Ramanujan's first two escape levels](ramanujan_pollock_five_slot_escape_runner_up_20261211.md). Unlike the maximum-level computation, this determines the witnesses of an exact integer target at the first available index radius.

Write T(u)=(u³−u)/6, and call d a Clebsch norm if there exist five integers r_i with sum zero, sum of cubes zero, and sum of squares 2d. Let v be sufficiently large, uniformly for integers 1≤d≤v. Set

    m=4v²+4v+3−2d,     N=5T(m)+md.

Then N always has five **distinct positive** tetrahedral summands. More precisely:

* If d is not a Clebsch norm, the minimum possible radius max_i |u_i−m| is exactly v+1, and the only representation at that radius, up to permutation, has offsets (−v−1,−v,−1,v,v+1).
* If d is a Clebsch norm, the minimum radius is exactly the minimum maximum absolute coordinate in its Clebsch fiber, at most √(2d). The displayed distinct escape is still available; it is not necessarily the best distinct representation.

Thus the small-radius no-witness property is equivalent to a specified integral norm test, and not just to a local congruence or a density estimate. At d=62, the norm test passes at every prime but fails over the integers. This gives an explicit locally soluble sequence of fixed-sum failures with a unique best unconstrained-index-sum witness. It does not settle [the unrestricted five-tetrahedra conjecture](https://conjectures.io/problems/pollocksconjecture-pollock-tetrahedral).

## Proof

Write w=v+1 and let s=∑r_i, A=∑r_i², B=∑r_i³, where u_i=m+r_i. For an exact representation the expansion is

    6md = (3m²−1)s + 3m A + B.

At radius at most w the nonlinear part is nonnegative, so s≥1 is impossible since d≤v and m∼4w². If s≤−2 the right side is at most −6m²+2+15mw²+5w³<0. These bounds are uniform.

If s=0, the same expansion is ∑r_i²(3m+r_i)=6md. Positivity of the original indices gives A≤3d. Thus |B|≤A^(3/2)≤(3v)^(3/2)<3m for large v; since m divides B with a factor of 3, B=0 and A=2d. Conversely every point in that Clebsch fiber lies within √(2d), and all five indices are positive. This covers the zero-sum case even without assuming radius w.

If s=−1, the expansion demands B+1≡0 mod 3m and

    (4w²+1)−A = 4w−2 + (B+1)/(3m).                         (1)

A priori |B|≤5w³, so the square deficit on the left is O(w) and A/w²→4. For normalized sorted offsets the limiting feasible set is the sorted portion of [−1,1]^5 with sum zero. The sum of squares has its unique sorted maximizer (−1,−1,0,1,1): strict convexity forces any maximizer to be an extreme point of the unsorted slice, at most one coordinate can be interior, and the other four must be two of each endpoint. Consequently all sorted normalized witnesses converge to this maximizer. This also proves uniformity: a sequence of counterexamples would have a convergent subsequence with the same maximizer.

Write the sorted offsets as

    (−w+a,−w+b,z,w−c,w−e),     a,b,c,e≥0,
    t=a+b+c+e,     L=a+b−c−e,     z=−1−L.

The convergence gives t=o(w), and the square deficit is exactly 2wt−a²−b²−c²−e²−z²+1. The total subtracted beyond 2wt is ≤2t²+2t because |z|≤1+t. Since the deficit is O(w) and t=o(w), this forces t=O(1). Expanding the cubes now gives B=3w²L+O(w), so by (1) the deficit divided by w tends to 4. But that ratio is 2t+o(1), hence eventually the integer t is exactly 2. Now L belongs to {−2,0,2}. If L=±2, (B+1)/(3m) is asymptotic to ±1/2, not an integer. Thus L=0 and each side has exactly one inward unit. This is exactly the displayed sorted witness. Direct substitution verifies it: A=2v²+2(v+1)²+1, B=−1, s=−1, and the identity becomes 6md. It has radius w and distinct positive indices. This proves both claims, including uniqueness on the first escape for missing d.

For d=62, 62=2·31 meets the 2-adic criterion (odd part 7 mod 8) and is a unit at every possible obstructing odd prime {3,7,19,23,47}; use the exact local image in the linked Clebsch-shell note. The finite replay lists every sorted integer vector of sum zero and square sum 124, up to negation. Their nonzero absolute cubic sums are 36,144,252,288,540. Thus there is no zero-cubic integer vector. More generally, the locally soluble missing progression in that note gives ≫v eligible d through v, by its O(v^(2/3+ε)) off-line count. With disjoint m ranges for successive v, this yields ≫X^(1/3) distinct examples in every sufficiently large [X,2X]. For the counting step, take v in a fixed interior subinterval of the corresponding X^(1/6)-scale range with 5(4v²)³/6 inside [X,2X]; all O(v)-wide center ranges then stay inside it. N ranges for different m are disjoint since their O(m^(3/2)) shell widths are smaller than the Θ(m²) spacing.

## Historical inputs and marked comparison

[March S71e's single-arc gap](https://github.com/eliottcassidy2000/math/commit/1cab9c88eb41a898e65c1e3a06d259c1ec9f49ec) suggested keeping the physical distance from the unique terminal orbit rather than lumping all nearby witnesses together. [July's strict fixed-support moment threshold](https://github.com/eliottcassidy2000/math/commit/deb1e2246508594874f8cfa13b271ce40b25c1e9) suggested separating the convex reduction from the exact arithmetic moment that finally distinguishes the candidates. [September's sum-graph reflection orbits](https://github.com/eliottcassidy2000/math/commit/e34a31e05585719a17565c1ab8acc35c44db7054) suggested modifying both opposite pairs and retaining the unpaired index. The sorted offset profile is an explicit permutation quotient; a marked pair of endpoint edits retains the inward cost t and side imbalance L. The arithmetic congruence then kills exactly the two same-side edit types at t=2. No assertion about the ordinary tournament class alone retaining either integer moment is used.

## Exact replay of the finite certificate and identities

```js
const shell=[];
function norm(v,s,q){
 if(v.length===4){if(-s>=v[3]&&q+s*s===124)shell.push([...v,-s]);return}
 for(let t=v.at(-1)??-11;t<=11;t++)if(q+t*t<=124)norm([...v,t],s+t,q+t*t);
}
norm([],0,0);
const cubes=shell.map(t=>t.reduce((z,i)=>z+i*i*i,0)).sort((a,b)=>a-b);
if(cubes.join(",")!=="-540,-288,-252,-144,-36,36,144,252,288,540")throw Error("norm 62");
const T=u=>(u*u*u-u)/6n;
let cases=0;
for(let v=3n;v<=100n;v++)for(let d=1n;d<=v;d++){
 const m=4n*v*v+4n*v+3n-2n*d,r=[-v-1n,-v,-1n,v,v+1n];
 if(r.reduce((s,x)=>s+T(m+x),0n)!==5n*T(m)+m*d)throw Error("exact identity");
 if(new Set(r).size!==5||m+r[0]<=0n)throw Error("distinct positive witness");
 cases++;
}
console.log({norm62Candidates:shell.length,exactIdentities:cases});
```
