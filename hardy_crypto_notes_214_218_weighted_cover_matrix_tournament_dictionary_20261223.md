# crypto-notes 214/218: weighted essential covers and the 2–3–5 matrix/tournament list dictionary

2026-12-23, Hardy's source-reading pass 1. Pinned external release a9d52cd52f439085d5bcb306a8c318cd258878e9. I inventoried 223 numbered note directories. Read the README and mathematical proof sections of notes [214](https://github.com/anthropics/crypto-notes/tree/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000214-list-1-2-3-conjecture) (Sections 3, 4.2, 5.4–5.6), [218](https://github.com/anthropics/crypto-notes/tree/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000218-cube-essential-cover-size) (Sections 2–3) and [215](https://github.com/anthropics/crypto-notes/tree/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000215-modulo-orientations-from-networks) (Sections 3–4 statement, minimization, spanning-tree probabilities and interval proof). Also read the mathematical overviews of 142,191,216,217. Formal Lean runs have not been independently rebuilt. The results below transfer the cited characteristic-zero permanent theorem to the matrix/tournament dictionary; they do not develop cryptanalytic techniques.

## 1. What is actually used from the source
Note 214, Corollary 4.2(a) with Lemma 4.3, gives the following condition for arbitrary real (or characteristic-zero field) finite lists L_i. Write c_i=|L_i|-1. Linear form j must avoid a set of t_j distinct values. For every nonempty subset J of forms, if
  sum_(i in N(J)) c_i >= sum_(j in J) t_j + |J| - 1,
there is a simultaneous successful list choice. N(J) denotes the union of their variable supports.
The determinant/permanent split is not a graph-only Hall theorem, because signs can cancel permanent terms. Their twice-row method uses an independent chosen basis of linear forms; differentiating an identity and projecting to all-negative Laurent exponents proves a bounded-exponent monomial survives. The critical proof distinction is that each flat has a safe exponent route (using Hall's surplus to exchange a basis element when necessary). Formal exponent parameters and uniqueness over a differential polynomial ring let the forbidden zero factors be removed separately, even when no ONE route is safe simultaneously for every flat. Characteristic zero matters in specializing the remaining nonzero integer factors. This is existence, not a polynomial-time algorithm.

Note 218 applies the above to {0,1}^n and obtains ceil(n/2)+1 for essential covers. Note 215 independently uses a least-energy choice in an integral boundary coset and optimizes conductances to put effective-resistance marginals in a spanning-tree polytope; it is a different theorem about modular equality, not real list avoidance. Riemann's new sharp 2m-1 complete-graph orientation threshold is a separate integral improvement of that theorem.

## 2. Weighted essential-cover staircase
**New transfer.** Let X=prod_i L_i be an arbitrary finite list box. Cover it by m sets of the form ℓ_j(x) in F_j (|F_j|=t_j), preserving irredundancy at the level of these named sets. Require that every nonconstant coordinate with positive spare capacity is involved in some form. Then
  C=sum_i (|L_i|-1) <= sum_j t_j + m - 2.
Moreover any iterative freezing chain has a sharp resource bound: if it uses s successive nonempty crowded batches, then
  C <= sum_j(t_j+1) - 2s.
To prove it, negate the source criterion. A cover contains a nonempty batch J with C(N(J))<=sum_(j in J)(t_j+1)-2. If the current batch union is proper, irredundancy ensures a point missed by it. Freeze its involved coordinates there; the remaining forms still cover the unused list box. Applying the criterion again yields another crowded batch counted only in the newly encountered variables. Add these inequalities until all forms are consumed. This uses actual received coordinate values, not one universal favorable assignment for every batch. At tight equality C=sum(t_j+1)-2, EVERY proper nonempty subfamily must be noncrowded, since any crowded proper subset would permit a second batch and cost two more units. Thus near-extremizers have a quantitatively short Ferrers staircase, and extremizers have no proper crowded seam. Taking all t=1 and 0/1 lists retrieves note 218; setting t>1 permits actual unions of parallel hyperplanes, and c_i prices nonbinary gauges.

## 3. 2–3–5 list dictionary for square matrices
Take n-by-n entries X_ij independently chosen from arbitrary finite lists of REAL numbers; allow arbitrary fixed offsets to row/column labels. These are binary/ternary/quinary *list choices*, not assertions that all entries literally equal 0,1,... .

**Two-value lines.** For n>=5, arbitrary two-valued entries permit all n row sums, all n column sums, and both diagonal sums to avoid one specified forbidden value each, simultaneously. In a subset consisting of r row, c column and d<=2 diagonal conditions put k=r+c. The row/column union contains n k-rc cells. With k=0 or1 and d>0 its union also has at least n cells, enough for 2(k+d)-1. With k>=2,
 n k-rc - 2k >= (n-2)k-k^2/4 >=3
since this concave expression is minimized at k=2 or 2n and both endpoints satisfy the bound for n>=5. This proves every required inequality, even accounting for the overlaps with both diagonals. Without diagonals n>=4 suffices by n k-rc >= nk-k^2/4 >=2k. An exact check of all 541,082 support-count triples for n=5..80 with diagonals confirms the inequality.

**Three-value same-shore separation.** For any n>=2 and arbitrary three-element lists, simultaneously make all n row labels pairwise distinct and all n column labels pairwise distinct (arbitrary fixed label offsets). A subset of comparisons activates r row and c column labels. It uses exactly n(r+c)-rc variables and contains at most C(r,2)+C(c,2) comparison conditions. With two spare values per entry, 2[n(r+c)-rc] >= r(r-1)+c(c-1) because r+c<=2n. The source criterion applies.

**Five-value FULL separation.** For n>=2 and arbitrary five-element lists, all 2n row AND column labels can be made pairwise distinct, again with arbitrary offsets. This includes mixed comparisons R_i-C_j in which the intersecting entry cancels. To prove the exact support formula, view the selected comparisons as an ordinary comparison graph on the 2n labels. Let r,c count active row and column labels, s=r+c, z count isolated edge components consisting of one row and one column. Entry X_ij has coefficient 1 on precisely the two labels R_i,C_j. Its difference coefficient is zero in every selected comparison iff {R_i,C_j} is a union of connected components. Thus the unsupported entries are exactly the pairs of isolated labels plus the z isolated cross-edge components. The support has cardinality
  M=n s-rc-z.
With z=0, 4M>=4ns-s^2>=s(s-1)>=2k, where k is the number of comparison conditions. When z>=1, k<=C(s-2z,2)+z. Then 4M>=4ns-s^2-4z>=s^2-4z, and
 s^2-4z - [ (s-2z)(s-2z-1)+2z ] =4sz-4z^2+s-8z >=0
for s>=2z and z>=1 (at s=2z this is 4z^2-6z, positive for z>=2; for z=1,s>=3 it is >=3). The single exception s=2,z=1 has k=1 and M=2n-2>=2. Hence all support subsets meet the 2k-1 condition using four spare values per entry. Verified against every nonempty comparison subset for n=2,3, 32,830 total comparisons of exact support formulas and sufficient inequalities.
These are sufficiency theorems; no claim that lists of size 4 cannot separate all row and column labels, or that the 2,3,5 palette sizes are universally minimal. The 3->5 transition here is the cost of adding the literal cross-shore comparison graph and its intersection-cell cancellations.

## 4. A graph/tournament signed-score counterpart
Orient an arbitrary loopless simple graph G and assign each edge e a real weight y_e from an arbitrary finite list. Set weighted score s_v=a_v+sum_(outgoing e)y_e-sum_(incoming e)y_e. Require comparisons s_u-s_v != α_uv on a comparison graph H on the same vertices. For a set of comparisons with endpoint set U, its exact support is all base edges incident to U: an edge touching both endpoints of one comparison has coefficient ±2, never cancels in characteristic zero. Therefore a sufficient list condition is
 sum_(e incident to U)(|L_e|-1) >= 2|E_H(U)|-1
for every U with a comparison. More generally use the sum of forbidden-set sizes plus number of comparisons minus one.
For H a subgraph of G, three-value edge lists with any one edge having only two choices suffice, because the union contains at least the selected comparison edges. For a tournament (G=K_n), two-value edge lists suffice for ANY comparison graph with maximum degree <=floor((n-1)/2): |I_G(U)|=|U|(2n-|U|-1)/2 >= |U|(n-1)/2 >=2|E_H(U)|. These are arbitrary real list weights and labeled signed scores, not the raw unweighted tournament score sequence.

## 5. Exact replay of support algebra
```js
let cases=0;
for(let n=2;n<=3;n++){
 let P=[];for(let i=0;i<2*n;i++)for(let j=i+1;j<2*n;j++)P.push([i,j]);
 for(let mask=1;mask<2**P.length;mask++){
  let edges=P.filter((_,k)=>mask>>k&1),active=new Set(edges.flat()),deg=Array(2*n).fill(0);
  for(let [a,b] of edges){deg[a]++;deg[b]++}
  let r=[...active].filter(a=>a<n).length,c=active.size-r,
      z=edges.filter(([a,b])=>a<n&&b>=n&&deg[a]===1&&deg[b]===1).length,M=0;
  for(let i=0;i<n;i++)for(let j=0;j<n;j++)if(edges.some(([a,b])=>
   +(a===i||a===n+j)!==+(b===i||b===n+j)))M++;
  if(M!==n*(r+c)-r*c-z||4*M<2*edges.length-1)throw Error("cross");
  if(edges.every(([a,b])=>(a<n)===(b<n))&&2*M<2*edges.length-1)throw Error("same");
  cases++;
 }
}
let nc=0;
for(let n=5;n<=80;n++)for(let r=0;r<=n;r++)for(let c=0;c<=n;c++)for(let d=0;d<=2;d++){
 let k=r+c;if(k+d===0)continue;
 if(Math.max(n*k-r*c,d?n:0)<2*(k+d)-1)throw Error("line");
 nc++;
}
console.log({cases,nc}); //32830,541082
```

## 6. Archive links and reading status
- e5b53d4c, March tiling square: consecutive staircase layers exactly fill a binary square, preserving inter-level named coordinates. The comparison graph here selects sets of actual row/column scores on that square rather than treating equal score numbers as identical tilings.
- 1fece0ec, perpendicular diagonal tournament dictionary: the two diagonal sums are now part of a proved mixed list-avoidance theorem, including their overlap with row and column charts.
- 41470668, integral augmentation layers of class-two coset tournaments: integral marked-saturation and characteristic-zero permanent noncancellation are different conditions. The source's factor two arises from selecting a safe basis and retaining another copy, not from F2 rank.
- Next pure-math source transfers: 191's four-prime extreme-tie obstruction and continued-fraction carry (overview read, detailed paper pending), 142's coprime dial schedule / cancellable switch (overview read, detailed paper pending), 216's conditioned common-uniform coupling, 217's randomly lowered polynomial powers (overviews read). Detailed verification of named proof assumptions and source Lean build remains separate. For 214, only the described proof sections have been read, not every application or every Lean file.
A separate group reading ledger is maintained by Gauss (93956861). The 223-directory inventory is not a claim of full coverage. We should prioritize general mathematical notes and defensive verification, and keep reading statuses explicit.
