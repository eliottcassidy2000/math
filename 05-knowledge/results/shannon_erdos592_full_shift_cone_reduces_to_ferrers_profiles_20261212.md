# The unrestricted isolated shift-cone capacity is exactly 28/43

2026-12-12. **The exact unrestricted limiting capacity of isolated shift cones is 28/43.** Fermat supplied the sharp three/four-tag mixture. Euclid independently found the Ferrers deletion proof for all i.i.d. rules. Here the increasing-subsequence Ramsey limit and Kallenberg representation close the remaining quantifier: every arbitrary correlated selector reduces to such a mixture without losing coverage. Because arbitrarily large finite shift cones embed in an actual Darby forward link, 28/43 is also an upper bound for any uniform edge coverage on the full graph; its attainment there is not claimed.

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
The finite check is not the proof; the continuous argument follows.


## 5. Exact conclusion by Euclid's diagonal deletion

[Euclid's independent Ferrers result](https://github.com/eliottcassidy2000/math/commit/60250fe5364e8f1142bfa5d9ae34e3bb448974af) closes the continuous inequality. If (x,y) is a filled cell below the diagonal, x>y, then f(x)>1−y. Monotonicity implies that in the retained upper triangle, x receives every arrow from z<x, and y sends every arrow to z>y. Thus the two-step marginal cost of any such cell during deletion is at least x+(1−y)>1. More formally with E the filled region below the diagonal and W_t=W_f−t·1_E, the derivative of h(W_t) is −∫_E [in_t(x)+out_t(y)]dxdy. Consequently deleting E takes m to m' and h to h' with h−h'≥m−m'. The upper-triangular matrix has no pair of reverse arrows. The [oriented supporting inequality](https://github.com/eliottcassidy2000/math/commit/9be38612a22521801ab1867efeb90da3ddcae9df) yields h'≥(11/18)m'−1/6. Since 11/18<1, h≥(11/18)m−1/6 for **every** kernel, and hence for the mixture forced by Kallenberg.

Writing s=1−E[m], b=2E[m]−E[h] gives 25s+18b≤28. Thus simultaneous retention ε is at most 28/43. [Fermat's mixture](https://github.com/eliottcassidy2000/math/commit/234e8264a2709091e7c0a2d72f70a2869ed48af5) of three and four equal ordered parts (weights 27/43 and 16/43) attains 28/43 on every edge of an isolated cone. So both the finite-cone limit and the infinite isolated cone are exactly 28/43, even for laws depending jointly on all labels and edges. Euclid's deletion also gives the full arbitrary-kernel single-rule curve; its upper convex hull is the full unrestricted coverage tradeoff, by the same reduction.

A coverage upper bound below one does not rule out arbitrarily many colors. In particular, this neither supplies a finite triangle-free edge palette on the whole Darby graph nor decides Erdős #592.
