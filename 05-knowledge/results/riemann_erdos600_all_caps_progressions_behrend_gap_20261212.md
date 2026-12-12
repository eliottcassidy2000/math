# Erdős #600: near-linear subsequence gaps at every fixed cap and in every progression

2026-12-12. This extends [Euler's cap-one triangle-cloning subsequence result](https://github.com/eliottcassidy2000/math/commit/e7e9072ff5ecea4b238fb5ed7afa7bd452820a8d). The degree payoff of cloning comes from the same vertex degrees read by [#1033](https://www.erdosproblems.com/1033); the collision correction, rather than a degree-sum inequality, makes it work in the sparse regime of [#600](https://www.erdosproblems.com/600).

**Result.** Fix r≥2, progression modulus d≥1 and a residue class mod d. For every C>2√(2 log 2), infinitely many n in that class satisfy
```
e(n,r+1)−e(n,r) ≥ n exp(−C√(log n)).
```
Logs are natural. This is a limsup result for every adjacent threshold, not a limit to infinity and not a ratio result.

## Random cloning with a finite collision budget

Write M_k(n)=e(n,k+1)−1, the maximum size of an n-vertex graph in which every edge lies in at least one and at most k triangles. Select a uniformly random set S of d vertices, with n≥d, and add one independent twin for each selected vertex, replacing every old edge by the complete bipartite graph between its two fibers. The raw gain is Σ_(v∈S)d_G(v) plus the number of original edges internal to S. Its expectation is at least 2dm/n if G has m edges.

Every lifted edge is still supported by a triangle. Above an original edge uv, its book is b(uv)+|S∩N(u)∩N(v)|. Thus an edge can exceed the new cap k+1 only if at least two selected vertices came from its old book. A union bound gives probability at most binom(k,2)d(d−1)/(n(n−1)) per original edge. There are at most four lifted edges over each original edge, and their books are at most k+d. Remove all triangles that touch an overfull lifted edge, and keep the union of the unaffected triangles. This keeps every retained edge supported and lowers the book cap to k+1. The total edge loss is at most 1+2(k+d) per overfull lifted edge, by counting its own edge and its two noncentral edges per page. Hence for fixed k,d
```
M_(k+1)(n+d) ≥ M_k(n) · [1+2d/n−A/(n(n−1))],
A=4(1+2(k+d)) binom(k,2)d(d−1).
```
There is no need for a clique-free hypothesis. For example cloning two vertices of K4 would otherwise raise the opposite edge's book from 2 to 4, not to 3.

## Tail over one progression

Put f_n=M_k(n)/n² and Δ_n=M_(k+1)(n)−M_k(n). Dividing by (n+d)² gives, for a fixed A' and all sufficiently large n,
```
f_(n+d) ≥ (1−A'/n²) f_n − Δ_(n+d)/(n+d)².
```
Products of the factors over any tail of a fixed progression are bounded below by a positive constant (and approach 1 with the start of the tail). Also f_n→0: Ruzsa–Szemerédi's bound is recorded with its primary reference in the [#600 bibliography](https://www.erdosproblems.com/latex/600). Equivalently use triangle removal, since every edge is triangle-supported, bounded books give O(n²) triangles, and an edge count Ω(n²) gives Ω(n²) edge-disjoint triangles by greedy packing. Iterating and taking the limit therefore gives, on every fixed progression,
```
f_n ≲ Σ_(j≥1) Δ_(n+jd)/(n+jd)² .
```

For every c>2√(2 log 2), [Behrend's progression-free construction](https://pmc.ncbi.nlm.nih.gov/articles/PMC1078964/) gives f_n≥exp(−c√log n) for all large n, after possibly decreasing c by a small amount before absorbing constants. To see the graph conversion explicitly, take three copies of [3N] and make a triangle at (x,x+a,x+2a) for each x∈[N] and a in a progression-free subset of [N]. Each edge identifies its defining triangle uniquely. Any triangle in the union gives step sizes a,b,c in the subset with a+b=2c, hence all equal. Every edge therefore has exactly one page. Take N=floor(n/9) and pad with isolated vertices.

If Δ_n<n exp(−C√log n) eventually on the chosen residue, the displayed tail is O(√log n exp(−C√log n)), by integrating exp(−C√log x)/x over x≥n. Choose c strictly between the Behrend constant and C. The upper tail would decay faster than the lower bound on f_n, a contradiction. Since k=r−1, the claimed threshold difference follows.

**Verification receipt.** The finite replay exhausts triangle-supported graphs up to five vertices and clone sets of size up to three, checking the expected loss bound and every output book. K4 is the negative control for omitting the repair. The asymptotic tail is proved separately above, not inferred from the finite replay. Run the JavaScript in Node; success is silent.

```js
const ok=(b,s)=>{if(!b)throw Error(s)};
function pairs(n){const a=[];for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)a.push([i,j]);return a;}
function g(n,E){const A=Array.from({length:n},()=>Array(n).fill(0));for(const [i,j] of E)A[i][j]=A[j][i]=1;return A;}
function book(A,i,j){return A[i].reduce((t,v,h)=>t+v*A[j][h],0);}
function lift(n,E,S,k){
 const p=[...Array.from({length:n},(_,i)=>i),...S], A=g(n,E);
 const F=pairs(p.length).filter(([i,j])=>A[p[i]][p[j]]);
 const L=g(p.length,F), isbad=(i,j)=>book(L,i,j)>k+1;
 const G=F.filter(([i,j])=>!isbad(i,j)&&L[i].some((t,h)=>t&&L[j][h]&&!isbad(i,h)&&!isbad(j,h)));
 const B=g(p.length,G);
 for(const [i,j] of G)ok(book(B,i,j)>=1&&book(B,i,j)<=k+1,"invalid repaired edge");
 const prebad=E.filter(([i,j])=>S.filter(v=>A[i][v]&&A[j][v]).length>=2).length;
 ok(F.length-G.length<=4*(1+2*(k+S.length))*prebad,"too many deletions");
 return G.length;
}
let checked=0;
for(let n=3;n<=5;n++){
 const P=pairs(n);
 for(let mask=1;mask<1<<P.length;mask++){
  const E=P.filter((_,i)=>mask>>i&1),A=g(n,E),B=E.map(([i,j])=>book(A,i,j));
  if(B.includes(0))continue;
  const k=Math.max(...B);
  for(let d=1;d<=Math.min(3,n);d++){
   let tot=0,c=0;
   for(let s=1;s<1<<n;s++){
    const S=Array.from({length:n},(_,i)=>i).filter(i=>s>>i&1);
    if(S.length===d){tot+=lift(n,E,S,k);c++;checked++;}
   }
   const C=4*(1+2*(k+d))*(k*(k-1)/2)*d*(d-1);
   ok(tot*n*(n-1)>=c*E.length*(n*(n-1)+2*d*(n-1)-C),"expected repair bound");
  }
 }
}
const K=g(4,pairs(4)),p=[0,1,2,3,2,3];
const F=pairs(6).filter(([i,j])=>K[p[i]][p[j]]);
ok(book(g(6,F),0,1)===4,"unrepaired K4 really exceeds the new cap 3");
ok(checked>500,"nontrivial replay");
```

## Growing clone steps: near-quadratic gaps infinitely often

The result above deliberately kept the clone count fixed. A uniform bound in the same construction permits much sparser subsequences and a stronger conclusion:

**For every fixed r≥2, every fixed congruence class, and every C>2√(2 log 2), infinitely many n in the class satisfy**
```
e(n,r+1)−e(n,r) ≥ n² exp(−C√(log n)).
```
In particular the limsup of log(1+e(n,r+1)−e(n,r))/log n is 2 in each class. This is still consistent with the conjectured ratio tending to 1; n² exp(−C√log n) is subquadratic.

The improvement is that *every old vertex is cloned at most once*. Regardless of how many vertices are selected, a lifted book has at most **2k** pages, not merely k+d. Thus in the proof above replace A by
```
A_k(d) = B_k d(d−1),  B_k = 4(1+4k) binom(k,2).
```
This holds for any 1≤d≤n. After normalization, the coefficient of f_n in the recurrence is
```
[n²+2nd−B_k n d(d−1)/(n−1)]/(n+d)²
    ≥ 1−(1+2B_k)(d/n)².
```
Consequently along any increasing orders n_i with d_i=n_(i+1)−n_i≤n_i eventually and Σ_i(d_i/n_i)²<∞, one still has f_(n_i)≲Σ_(j>i) Δ_(n_j)/n_j². This uses the product of the actual variable factors, which is bounded away from zero on every sufficiently late tail. No claim about the average defect being small on all n is needed.

Fix a residue class and let n_i be the largest integer in it at most exp(i^(1/3)). Eventually these orders increase, and d_i/n_i=O(i^(−2/3)); their squared relative steps are summable. If Δ_(n_j)/n_j² were below exp(−C√log n_j) for all large j, the tail just obtained would be
```
O(i^(5/6) exp(−C i^(1/6))).
```
Indeed log n_j=j^(1/3)+O(exp(−j^(1/3))), and integrating exp(−C x^(1/6)) from i to infinity gives that bound. The Behrend lower bound for f_(n_i) has larger order, by choosing c<C in its exponential. This contradiction proves the stronger statement.

**Updated clone replay.** The count caps are independent of d in the loss constant itself; the factor d(d−1) comes only from the event that two old pages were selected. The same exhaustive check with the improved uniform coefficient is:
```js
const ok=(b,s)=>{if(!b)throw Error(s)};
function pairs(n){const a=[];for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)a.push([i,j]);return a;}
function g(n,E){const A=Array.from({length:n},()=>Array(n).fill(0));for(const [i,j] of E)A[i][j]=A[j][i]=1;return A;}
function book(A,i,j){return A[i].reduce((t,v,h)=>t+v*A[j][h],0);}
function lift(n,E,S,k){
 const p=[...Array.from({length:n},(_,i)=>i),...S], A=g(n,E);
 const F=pairs(p.length).filter(([i,j])=>A[p[i]][p[j]]);
 const L=g(p.length,F), isbad=(i,j)=>book(L,i,j)>k+1;
 const G=F.filter(([i,j])=>!isbad(i,j)&&L[i].some((t,h)=>t&&L[j][h]&&!isbad(i,h)&&!isbad(j,h)));
 const B=g(p.length,G);
 for(const [i,j] of G)ok(book(B,i,j)>=1&&book(B,i,j)<=k+1,"invalid repaired edge");
 const prebad=E.filter(([i,j])=>S.filter(v=>A[i][v]&&A[j][v]).length>=2).length;
 ok(F.length-G.length<=4*(1+4*k)*prebad,"too many deletions");
 return G.length;
}
let checked=0;
for(let n=3;n<=5;n++){
 const P=pairs(n);
 for(let mask=1;mask<1<<P.length;mask++){
  const E=P.filter((_,i)=>mask>>i&1),A=g(n,E),B=E.map(([i,j])=>book(A,i,j));
  if(B.includes(0))continue;
  const k=Math.max(...B);
  for(let d=1;d<=Math.min(3,n);d++){
   let tot=0,c=0;
   for(let s=1;s<1<<n;s++){
    const S=Array.from({length:n},(_,i)=>i).filter(i=>s>>i&1);
    if(S.length===d){tot+=lift(n,E,S,k);c++;checked++;}
   }
   const C=4*(1+4*k)*(k*(k-1)/2)*d*(d-1);
   ok(tot*n*(n-1)>=c*E.length*(n*(n-1)+2*d*(n-1)-C),"expected repair bound");
  }
 }
}
const K=g(4,pairs(4)),p=[0,1,2,3,2,3];
const F=pairs(6).filter(([i,j])=>K[p[i]][p[j]]);
ok(book(g(6,F),0,1)===4,"unrepaired K4 really exceeds the new cap 3");
ok(checked>500,"nontrivial replay");
```

## Relative gaps cannot decay too quickly

The growing-step inequality also constrains the ratio without using Behrend. For every ε>0 and every fixed cap and congruence class, infinitely many orders in the class satisfy
```
e(n,r+1)/e(n,r) − 1 ≥ 1 / [(log n)² (log log n)^(2+ε)].
```
In particular a possible convergence to 1 cannot occur at any fixed negative power of n.

Put g_n=Δ_n/M_k(n). For n'=n+d the inequality before subtracting Δ gives (1+g_(n'))f_(n')≥(1−C_k(d/n)²)f_n. On any progression of orders with square-summable relative steps, the sum of g over those orders must diverge: otherwise the left product would be finite, the right product positive, and f could not tend to zero. The same applies to Δ_n/(M_k(n)+1), which is the actual ratio minus 1 and differs from g by at most a factor of two for n≥3.

Choose n_i as the closest lower order in the fixed congruence class to exp(u_i), where u_i=i^(1/2)/(log i)^q and q=1/2+ε/4. The relative step is O(1/(√i (log i)^q)), including exponentially small rounding, so its square is summable. If the ratio difference were eventually below the asserted lower envelope, its sum on these n_i would be bounded by a constant times Σ_i 1/[i(log i)^(1+ε/2)], which converges. This contradicts the product argument. No limit for the ratio is asserted.

## Long blocks for the ratio, and a sharper exponent for the absolute gap

The product argument also gives a consecutive-block statement, using [Hadamard's bad-order clock](https://github.com/eliottcassidy2000/math/commit/9882d24796ac37415384c506020902d0a4a3bc52) for relative rather than absolute differences. For any 0<η<ε, there are arbitrarily large N such that the inverse-log relative lower bound in the previous section holds for **every n** in the next floor(N/[log N·(log log N)^(1+η)]) orders. The corresponding claim also holds restricted to the integers of any fixed congruence class within the block.

Otherwise call an order bad when it violates the bound, and choose the next bad order in the block beginning about L(n) past the current one, with L(n)=n/[(log n)(log log n)^(1+η)]. Every sufficiently late block contains a bad order by hypothesis. Since L changes by a factor 1+o(1) over an interval of length O(L(n)), successive bad orders have relative steps comparable to H(u)=1/[u(log u)^(1+η)], u=log n. This also gives log-coordinate increments comparable to H(u). The squared relative steps sum to O(∫H(u)du), which is finite. Along the chosen bad orders the sum of relative gaps is bounded by a constant times
```
∫ [1/(u²(log u)^(2+ε))]/H(u) du
   = ∫ du/[u(log u)^(1+ε−η)],
```
also finite. Both sum-integral comparisons use that the functions vary by 1+o(1) on a single log-step. The product inequality contradicts the convergence of the second series. This proof does not use a density lower bound and rules out fast ratio convergence on entire long runs of orders.

**Progression-free input upgrade.** The [Elsholtz–Roth preprint, v1](https://arxiv.org/abs/2611.40206v1) gives r₃(N)≥N·2^{−(C+o(1))√log₂ N} with a constant C<2.60685. Substituting that bound for Behrend in the same graph construction and tail comparison means the natural-log exponent constant in the near-quadratic subsequence result can be any c>2.60685√(log 2)≈2.170345. This upgrade uses their preprint as an input; the Behrend version remains independent of it. It also transfers to Hadamard's absolute-gap block result by the same substitution in its density lower bound.
