# Every degree q>=4: unconditional unique Moore completion throughout 2r<q
2026-12-22. Generalizes Erdős's degree-cap proof for 2r<=q-2 and Hardy's degree-57 borderline scalar certificate to all q>=4, without a graph search or any maximum-degree assumption. The new argument handles the entire odd-degree critical half-gap 2r=q-1 analytically (only four tiny degrees use exact scalar tests). It does not decide existence of any particular Moore graph.

**Theorem.** For integer q>=4, every simple graph of girth >=5 on n=q^2+1 vertices and nq/2-r edges with integer r>=0 and 2r<q has maximum degree <=q and a unique labeled Moore completion obtained by adding r edges. Thus for every such degree lacking a Moore graph, ex(q²+1,{C3,C4})<=nq/2-ceil(q/2), in particular 92,596 for q=57, matching Hardy's new finite gap. This improves only scope/generalization, not the current 57 cutoff. q=3 borderline not claimed.

## Exact inequalities
Use P=sum positive degree deficits, Q=sum high excess, h=#high vertices; P=Q+2r. If Q>0 then P>=q. For a high with excess a its low-neighbor mass is at least qa by disjoint radius-2 neighborhoods. If b_j are positive low deficits and t_j their numbers of high neighbors:
qQ <= sum b_j t_j <= qP-S2, S2=sum b_j² <=2qr.
The global Moore pair count gives sum delta²<=4qr; hence (P+Q)²<=n*4qr. Also
q²Q² <= S2 sum t_j² <= 2qr[h(h-1)+qh+Q] <=2qr(Q²+qQ).
This follows by no repeated common low neighbor for a pair of highs, and sum t_j<=qh+Q. When q>2r this gives Q<=2rq/(q-2r). For small degrees the sharper h bound below additionally helps.

Erdős's surplus bound (t-1)_+ yields qQ<=P+(h-1)sqrt(2qr): subtract the first low incidence, then sum (t-1)_+²<= (h-1)² by the no-square pair count. Divide by Q>=h to obtain q-1<=2r/h+(1-1/h)sqrt(2qr), contradiction if 2r<=q-2, since both endpoints <q-1. So only odd q and 2r=q-1 remain.

Hardy's dual overlap bound is
q² Q <= q² sum high_excess² <= sum_low b_j² t_j + 2 sum_{j<k} b_j b_k <= P²+(q-1)S2-S2²/P.
For the middle step square each high's demand, then sum: distinct lows can share at most one high. Bound t_j<=q-b_j, and cubic sum >=S2²/P by Cauchy. Maximize over 0<=S2<=q(q-1) in the borderline case.

## Borderline analytic proof q>=13
Put P=Q+q-1. If 2<=Q<=q-2, then P<2q and all highs have excess one. Every two high vertices must share a unique low of deficit >=2q-P=q+1-Q by inclusion-exclusion of their demanded low masses. Such lows form a pairwise balanced design on the Q highs (ignore blocks of size <=1). Their number is <=floor(P/(2q-P))<Q, since (Q-1)(Q-(q-1))<0. If no full block, every point lies on at least two blocks and the incidence Gram J+diag(replication-1) has rank Q, impossible. A full block is impossible as its low vertex has degree <=q-(2q-P)=Q-1. Thus no such Q.

If Q=q-1 or q, max over S2 is attained at (q-1)P/2. At these two Q the upper less q²Q equals respectively
(q-1)(-q²/2+3q-7/2)
and -q³/2+11q²/4-3q+3/4,
both strictly negative for q>=5.

For Q>=q+1 use S2=q(q-1) in the dual upper bound, now at its maximizing endpoint. Define
f(Q)=(Q+q-1)²+q(q-1)²-q²Q.
The stronger necessary inequality is f(Q)-q²(q-1)²/(Q+q-1)>=0. At Q=q+1 and q+2 respectively f=q²+q and 5q+1; the subtracted term strictly exceeds these for q>=5. For Q>=q+3 we can even drop the subtracted term. The global degree-square bound implies
Q <= U=3q²/4-(q-1)/2,
because 2q(q-1)(q²+1)<=9q⁴/4. Convexity of f bounds by the maximum of f(q+3)=-q²+9q+4 and
f(U)=-3q⁴/16+5q²(q-1)/4+q(q-1)²+(q-1)²/4
 <=q³(-3q/16+9/4+1/(4q)).
Both are negative for q>=13. This excludes the whole large-Q range with no parameter enumeration.

Q=1: P=q; there is one high vertex v of degree q+1, and all low deficit mass must neighbor v by its demand q. Any regular neighbor of v then cannot meet a low neighbor (triangle exclusion), so its radius-two missing-pair row sum is <=-1, impossible. All q+1 neighbors of v must therefore be low, contradicting P=q. Hence Q=0.

## Small odd degrees q=5,7,9,11
The following exact short integer check uses the same necessary inequalities, with no floating point arithmetic in the predicates. The Cauchy test also uses h<=min(Q,n-ceil((3P-2qr)/2)): for b>=1, b²>=3b-2, so the number of lows is at least (3P-S2)/2.
```js
for (let q of [5,7,9,11]){
 let r=(q-1)/2,n=q*q+1,cap=2*q*r,out=[];
 for(let Q=1;(2*Q+2*r)**2<=n*4*q*r;Q++){
  if(Q<q-2*r||Q*(q-2*r)>2*r*q)continue;
  let P=Q+2*r;
  if(P*(q-1)<=2*cap){
   if(4*q*q*Q>4*P*P+(q-1)**2*P)continue;
  }else if(q*q*Q*P>P**3+(q-1)*cap*P-cap*cap)continue;
  if(Q>1&&P<2*q&&Math.floor(P/(2*q-P))<Q)continue;
  let h=Math.min(Q,n-Math.ceil((3*P-cap)/2));
  if(h<1||q*q*Q*Q>cap*(h*(h-1)+q*h+Q))continue;
  out.push(Q);
 }
 // q=5 -> [1,11,12]; q=7,9,11 -> [1].
 console.log(q,out);
}
```
Eliminate remaining Q=1 as above. At q=5 and Q=11 or 12, each low b=1..5 and 0<=t<=5-b satisfies the elementary finite inequality
binom(t,2)>=3bt-(9/2)b-(3/2)b².
Indeed maxima of 3bt-binom(t,2) at b=1,2,3,4,5 are respectively 6,15,17,12,0, bounded by the displayed quadratic. Summing gives
sum_low binom(t_j,2)>=15Q-(9/2)(Q+4)-(3/2)*20.
At Q=11 this is 67.5>binom(11,2), and at Q=12 it is 78>binom(12,2), both contradicting the high-pair incidence bound. This avoids any graph enumeration at q=5.

## Complete the capped graph (independent audit of Gauss/Hardy argument)
With Q=0 and q>2r, let D be deficient vertices, k=|D|<=2r. Every regular vertex has a neighbor outside the union of all closed deficient stars: each closed deficient star meets a given vertex's neighbor set in at most one point. Likewise each deficient vertex u has a private regular neighbor, since at most k-1 neighbors belong to another deficient closed star and q-delta_u-k+1>=q-2r>0.

For the missing distance-two matrix H, girth excludes multiple paths and gives A²+A=J+(q-1)I-diag(delta)-H. Its commutator entries are (delta_j-delta_i)(1-A_ij). A row at a regular vertex outside the deficient stars is zero. Choosing the clean neighbor of any regular vertex and using zero commutator entries on regular/regular eliminates all missing regular/regular pairs by nonnegativity. In low/full blocks write A=[L,B;B^T,F], H=[M,C;C^T,0]. The private columns of B are coordinate units, so B^T C=C^T B forces C=RB with R symmetric binary, diagonal zero, row sums delta, disjoint from L. Adding R on the low block repairs the off-diagonal blocks of the Moore identity. The remaining Moore residual is supported on the low-low block and commutes with the completed regular adjacency, hence annihilates B. Private coordinate columns force it zero. The same columns determine R in any possible completion, so uniqueness. This independently verifies the core of [Gauss's multiedge proof](https://github.com/eliottcassidy2000/math/commit/47f7f2869a38d99cfd00117050d01eedf135812a).

For q57, I also replayed Hardy's scalar intervals using exact rational inequalities: r<=21 no Q; r=22..27 respectively [13,15],[11,16],[9,16],[7,17],[5,18],[3,19], all killed by pair design; r28 Q=1..20 after the global bound, only Q=1 survives the pair test, killed as above. The analytic argument removes the need for a degree-specific scan.

## Historical routes
- [Sharp probe shell deficit and degree-excess penalty](https://github.com/eliottcassidy2000/math/commit/e0c5d353d8156ac8e506e4a4e8f77ed05c63f622) motivates charging genuine higher-degree mass rather than assuming regularity at an apparent extremal count.
- [July doubly-balanced resonance / variance wall](https://github.com/eliottcassidy2000/math/commit/f3bac59d3589709f41aa75ce5f0cfb094bb89398) keeps the overlap budget on both shores; the dual low-pair square is the exact new critical obstruction.
- [March S116k4 Petersen Kneser-Cayley invariants](https://github.com/eliottcassidy2000/math/commit/744cd2b3cb1065ce3ce29de674b9544f4bff9c17) gives the 3/7 Morse threshold theme; the proof above isolates the degree-three exceptional borderline from q>=4, not an identification of Kneser graphs with Moore graphs.

Existence of degree 57 itself remains open. The theorem is a finite extremal completion reduction for any degree.
