# Full shift-cone coverage reduces without loss to a single Ferrers boundary per draw

2026-12-12. Continuing the [oriented i.i.d. calculation](https://github.com/eliottcassidy2000/math/commit/9be38612a22521801ab1867efeb90da3ddcae9df) and [Weil's unrestricted bound](https://github.com/eliottcassidy2000/math/commit/86283a49dcfeb3e97bd2e9d1071470320ffe4798): on the isolated infinite shift cone, **arbitrary randomized triangle-free coverage** is equivalent to mixing at most two deterministic Ferrers rules applied to independent marks. The equivalence also characterizes the limit of the finite cone capacities, and hence yields upper bounds for Darby's actual Γ₁. It does not determine whether a non-oriented Ferrers profile improves 28/43.

## 1. Keep only the spoke pattern, then homogenize it

Write X_ij for the omission indicator of the spoke at (i,j), i<j. Given any joint law of these bits, greedily keep every base edge (i,j)—(j,k) for which X_ij or X_jk is one. This is admissible and dominates every admissible selector using those same spokes because the shift base is triangle-free.

We may make the law of X invariant under taking increasing subsequences of the index set without lowering either minimum coverage. For a finite accuracy parameter N, color each increasing k-tuple, for k≤N, by the law of all its internal omission bits, rounded coordinatewise on a grid of mesh 1/N. Apply infinite Ramsey to these finitely many finite colorings, taking successive infinite subsets. Now take the laws on the first N labels of the thinned sets and pass to a diagonal subsequential limit of every finite restriction. Any two fixed increasing k-tuples acquire identical laws in the limit. Uniform marginal inequalities on a pair and on the two spokes at a triple pass to that limit as well. The finite-dimensional laws are consistent and hence define an infinite array.

For finite cones, capacities decrease with n. Taking subsequential limits of their optimizing laws on each fixed initial segment gives an infinite law retaining each edge with probability at least the limiting capacity. Thus the same homogenization applies to the limit whether or not the full infinite cone embeds in the ordinal graph.

## 2. Independent marks are now a representation, not an assumption

[Kallenberg's jointly contractable array representation](https://www.stat.berkeley.edu/~aldous/206-Exch/Papers/kall-highlights.pdf), section 2, applies to the upper-triangular omission bits. With one common random parameter q, independent vertex marks U_i, and independent pair marks U_ij, it represents X_ij as a common measurable function of (q,U_i,U_j,U_ij) for i<j. Integrating out each pair mark gives a kernel W_q(x,y) in [0,1]; no antisymmetry condition is imposed. Conditional on q define
```
f(x)=∫W_q(x,y)dy,   m=∫f,   h=∫ W_q(x,y) f(y) dxdy.
```
The pair and triple probabilities before mixing are 1−m and 2m−h. The formula for h uses independent pair marks for the two distinct edges sharing a pivot. All higher-order dependence in the original model has been compressed without loss for these two tests.

## 3. Put the omitted cells in the cheapest columns

Sort the row mass f into decreasing order. Formally one can pull back the kernel to an atomless uniform space ranked by f, breaking ties with independent marks, without changing m or h. The cheapest targets now lie on the right. In every row of fixed mass f(x), the integral of the target cost f(y) is minimized by putting all its mass in the rightmost interval of that length, by the elementary rearrangement inequality for a decreasing cost. This is legal **simultaneously**, because the costs depend only on the row sums, which are unchanged. Thus the optimal replacement is
```
W_f(x,y)=1[y>1−f(x)],
m(f)=∫ f(x)dx,
h(f)=∫_0^1 ∫_(1−f(x))^1 f(y)dy dx,
```
where f is any nonincreasing function from [0,1] to [0,1]. This is a Ferrers diagram after reflection of the column axis. Every such rule actually runs on an isolated cone. Bidirectional membership is allowed; declaring all resulting matrices to be tournaments would lose exactly the case still at issue.

Therefore the full limiting capacity is the maximum of min(s,b) over the convex hull of the planar points (1−m(f),2m(f)−h(f)). Monotone profiles are compact in L1 by Helly and their images continuous: the L1 distance of two right-filled boards is the L1 distance of their row profiles, and a two-spoke event changes by at most twice that distance. The convex hull is compact. The maximum can be chosen on a supporting face of its upper boundary, and that face is a point or segment, so no more than two boards are needed in a global mixture.

## 4. Finite, exact, convergent search

At grid resolution n, enumerate nonincreasing vectors n≥d₁≥⋯≥d_n≥0. The board is a partition inside an n by n square, with binomial(2n,n) possibilities instead of 2^(n²). Its two statistics are
```
m = Σ d_i / n²,   h = Σ_i Σ_(j>n−d_i) d_j / n³.
```
Approximating a monotone f from below by the value at the right endpoint of each grid interval loses at most 1/n in integral. Rounding those values down to multiples of 1/n loses at most another 1/n. Therefore the grid mixture optimum differs from the unrestricted one by at most 4/n in coverage, using the two-spoke event bound. This is a certificate of convergence, not a practical assertion that a direct high-resolution enumeration is cheap.

The supporting line for 28/43 from the oriented problem is 11m−18h≤3. Exhaustive Ferrers enumeration at every n=1,…,12 checked 3,660,540 profiles and never exceeded 3. Equal three- and four-part staircases achieve equality at n=12. Exact replay:
```js
let total=0;
for(let n=1;n<=12;n++){
  const d=Array(n).fill(0), S=Array(n+1).fill(0); let best=-Infinity;
  function enumerate(i,k){
    if(i<n){for(let r=0;r<=k;r++){d[i]=r;enumerate(i+1,r);}return;}
    total++;
    for(let j=n-1;j>=0;j--)S[j]=S[j+1]+d[j];
    let h=0;for(const v of d)h+=S[n-v];
    best=Math.max(best,11*n*S[0]-18*h);
  }
  enumerate(0,n);
  if(best>3*n**3)throw Error("counterexample at n="+n);
  console.log(n,best,n**3);
}
console.log(total);
```
A continuous proof of that single supporting inequality would close the gap for isolated shift cones; the finite check is not such a proof. A refuting Ferrers board need not by itself improve the balanced minimum, but would expose a new direction on the exact feasible frontier. Coupling the selectors of distinct overlapping cones is still a separate requirement for Erdős #592.
