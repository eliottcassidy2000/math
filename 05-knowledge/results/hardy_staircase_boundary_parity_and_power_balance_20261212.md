# Staircase boundaries, odd and even returns, and the power-balance rail

A continuation of [the two staircase charts](https://github.com/eliottcassidy2000/math/blob/88cf2866f89d4a8048d22c33499f03daf99e5e28/07-reflections/the-two-staircases.md), [the original consecutive towers](../../07-reflections/triangular-power-balance-towers-and-additive-square-bridges.md), and [the prior parity-gated power bounds](consecutive_power_balance_and_parity_gap_20261209.md). Exact operations survive between the models below, but not every observable survives every operation.

## 1. The L and the double hypotenuse are the same marked path, not the same metric set

In the integer staircase x,y≥0, x+y≤k, keep both axis legs, or instead the two layers x+y=k and x+y=k−1. Use unit grid edges. The legs read from (0,k) to (k,0) as k down-steps followed by k right-steps. The two hypotenuse layers read between the same endpoints as k alternating down-right pairs. Both induced graphs are a path on 2k+1 vertices. Match them by distance from the first endpoint; the even positions along the L go to the outer layer, odd positions to the inner layer. Transforming the first path word to the second requires exactly k(k−1)/2 adjacent down-right commutations: the j-th right-step crosses k−j down-steps. This counts the cells between the two paths, not just the equality of their lengths. At k≥2 the L has straight pairs with endpoint distance 2, while every two-step pair in the zigzag has endpoint distance sqrt(2). The identification preserves the path metric, not all Euclidean distances or arbitrary tournament statistics. Adding two boundary layers preserves the order-parity lane in the marked tournament chart.

Close the path by an abstract edge to get the odd cycle C_(2k+1), for k≥1. It is degree-two Moore at diameter k, with exactly two vertices at each nonzero distance from a basepoint. The even close-by C_(2k+2) has one antipode at its diameter k+1; it misses the Moore bound by one vertex. Their mod-two Laplacian kernels solve u_(i−1)=u_(i+1): dimension one on an odd cycle, two on an even cycle. Separately, a tournament's skew sign matrix reduces mod two to J+I, so its nullity is one at odd order and zero at even order. These are exact parity observables at every size; they are different operators, not a theorem about a common limiting distribution.

For the Hadwiger–Nelson connection, the two open paths are already planar unit-distance graphs, but their end-to-end chord has Euclidean length k sqrt(2), not 1. A separately realized regular polygon gives actual unit-distance cycles, requiring three colors for odd order and two for even. This is a parity control, not a plane chromatic-number improvement. For the distinction between abstract planarity and metric constraints, see [the unit-distance definition in the planar coloring literature](https://drops.dagstuhl.de/storage/00lipics/lipics-vol164-socg2020/LIPIcs.SoCG.2020.47/LIPIcs.SoCG.2020.47.pdf).

## 2. K5 and K3,3: an exact local move, with a quadratic boundary

They are not literal plane duals. Replace a triangle of K5 by a three-arm star with a new center. The three old triangle vertices then form one part of K3,3, and the new center and the two untouched vertices form the other part; the untouched pair retains one extra edge. Deleting that one edge gives K3,3. This is a different exact route from the [archive's two Petersen reductions](petersen_kuratowski_flow_triangles_20261128/README.md).

For three terminal potentials x,y,z, the quadratic triangle energy equals three times the least quadratic star energy (minimize over the center):
```
(x−y)^2+(y−z)^2+(z−x)^2 = 3 min_t [(x−t)^2+(y−t)^2+(z−t)^2].
```
Thus the triangle-to-star move is an exact quadratic contraction, retaining the other edge until the explicit deletion. For integer p≥3, no choice of positive star conductances reproduces the triangle's unit-weight p-energy on every terminal input. First, terminal triples (1,0,0) and its two reorderings force equal star weights: with all weights summing to W, the response for one weight s is (s^(−1/(p−1))+(W−s)^(−1/(p−1)))^(−(p−1)), strictly increasing up to W/2 and symmetric. Three positive weights giving the same value must coincide, since two distinct values giving the same response would already sum to W. For equal arms the required common multiplier from (1,0,0) is (1+2^(1/(p−1)))^(p−1); from (−1,0,1) it is 1+2^(p−1). The former is greater than sqrt(2)·2^(p−1) by AM–GM, and this is greater than the latter for p≥3. Thus the quadratic graph operation does not lift unchanged to higher power energies. Neither Kuratowski graph is itself a planar unit-distance graph: even K2,3 would require three distinct intersection points of two unit circles.

## 3. The consecutive rails and a uniform obstruction to the growing exponent

For n≥1 and exponent p, compare n+1 consecutive bases x−n,…,x to the next n bases x+1,…,x+n. Put S=n(n+1). The known positive centers for p=1,2 are x=S,2S. Thus p=1 partitions square shells [n²,(n+1)²−1]; p=2 starts at 2n²+n and has the Pythagorean compression (2n+1,2S,2S+1). The odd leg is literally the order of the cycle above with k=n. A one-step Collatz test keeps the right mark: write m(x)=(x²−1)/2 for the square center, and for the odd shortcut T(x)=(3x+1)/2 obtain
```
4m(T(x))−9m(x)=3(x+1).
```
Adding the correction x+1 to m(x) restores exact multiplication by 9/4, since m(x)+x+1=(x+1)^2/2. At x=2n+1 the odd-cycle lane is preserved by this one odd step iff n is odd. This transports a marked expression, not a proof of any Collatz orbit claim.

**New uniform bracket.** For every p≥3 and S≥p²/12 the positive real balance center satisfies
```
 (p−3)/12 < x−pS < (p−2)/12.
```
Consequently there is no positive rational center in this range, in particular no positive consecutive (or equal-stride rationally scaled) instance with p terms against p−1 terms for any p≥3. The last application takes n=p−1. The bound sharpens the prior n≥ceil(p/2) sufficient range, without settling all smaller n.

Pair x−j with x+j and divide the equation by x^(p−1). The root is unique and lies above A=pS. With delta=x−A, the first nonconstant odd moment gives
```
delta = alpha (A/x)^2 + E,     alpha=(p−1)(p−2)/(12p),
```
because sum j³=S²/4. The remaining higher odd terms are nonnegative. Relative to the cubic term, use sum j^h ≤ n^(h−3) sum j³, and binomial(p,h)/binomial(p,3) ≤ 6p^(h−3)/h!. Since x≥pS, their combined ratio is at most the sum of 6/[h!(n+1)^(h−3)] over odd h≥5, less than 1/[19(n+1)²] by bounding the series geometrically. Therefore for S≥p²/12,
```
delta ≤ alpha + p/[228(n+1)^2] < (p−3)/12 + (1/6+1/19)/p < (p−2)/12.
```
For the other side, delta≥alpha(1+delta/A)^(−2)≥alpha−2alpha delta/A. Both alpha and delta are less than p/12, so the loss is strictly less than p/(72S)≤1/(6p). Since alpha=(p−3)/12+1/(6p), the lower endpoint is strict. There is no integer between these consecutive twelfths. Any rational center of the normalized equation would be integral by its monic polynomial, completing the exclusion.

## 4. Dropping consecutiveness really changes the problem

The following are disjoint positive bases with exactly p terms against p−1. They minimize the largest base for each displayed p by the exhaustive bounded replay below. This is not a claim of priority or of existence for every exponent.

| p | more terms | fewer terms | common sum |
|---:|---|---|---:|
|3|1,5,9|7,8|855|
|4|2,3,5,12|4,9,11|21458|
|5|1,5,10,13,14|8,9,11,15|1012243|
|6|2,6,7,9,16,17|1,10,11,13,18|41610595|
|7|6,10,12,15,17,18,20|2,5,7,9,11,22|2519529824|
|8|2,5,9,11,15,16,22,24|1,6,7,14,17,18,25|172066842116|

The next useful question is which nonconsecutive changes of the support preserve the moment equation while preserving a geometric mark, not whether a scalar count alone certifies the same graph. A unit-distance realization, a combinatorial boundary fold, and a power-sum identity require three different checks.

## Replay

Exact 471 rational brackets across exponents 3–120, 64 boundary paths, and exact disjoint subset-sum comparisons up to the exhibited maximum for each row. The power-sum enumeration's numeric sums are exact integers below 2^53.
```js
const must=(z,s)=>{if(!z)throw Error(s)};
const pow=(x,p)=>x**BigInt(p);
function defect(p,n,t){
 let z=pow(t,p);for(let j=1;j<=n;j++){const u=12n*BigInt(j);z+=pow(t-u,p)-pow(t+u,p);}return z;
}
let brackets=0;
for(let p=3;p<=120;p++){
 let first=1;while(12*first*(first+1)<p*p)first++;
 for(const n of new Set([first,first+1,p-1,2*p])){
  const X=12n*BigInt(p*n*(n+1));
  must(defect(p,n,X+BigInt(p-3))<0n&&defect(p,n,X+BigInt(p-2))>0n,'pivot');brackets++;
 }
}
for(let k=1;k<=64;k++){
 const A=[],B=[];for(let i=0;i<=k;i++){A.push([0,k-i]);B.push([i,k-i]);if(i<k)B.push([i,k-1-i]);}
 for(let i=1;i<=k;i++)A.push([i,0]);
 for(const P of [A,B])for(let i=0;i<P.length;i++)for(let j=i+1;j<P.length;j++){
  const d=Math.abs(P[i][0]-P[j][0])+Math.abs(P[i][1]-P[j][1]);
  must((d===1)===(j===i+1),'boundary path');
 }
 let swaps=0;for(let i=1;i<=k;i++)swaps+=k-i;
 must(swaps===k*(k-1)/2,'area');
}
console.log({brackets,staircases:64});
function run(p,B){
 const pow=Array.from({length:B+1},(_,j)=>j**p),all=new Map();
 function visit(k,lo,s,used,vals,emit){
  if(!k){emit(s,used,vals);return;}
  for(let j=lo;j<=B-k+1;j++){vals.push(j);visit(k-1,j+1,s+pow[j],used|(1n<<BigInt(j-1)),vals,emit);vals.pop();}
 }
 visit(p-1,1,0,0n,[],(s,m,V)=>{let T=all.get(s);if(!T)all.set(s,T=[]);T.push([m,[...V]]);});
 let best=null;
 visit(p,1,0,0n,[],(s,m,V)=>{const T=all.get(s);if(!T)return;for(const [z,W] of T)if((z&m)===0n){const top=Math.max(V.at(-1),W.at(-1));if(!best||top<best.top)best={top,L:[...V],R:W,sum:s};}});
 return {p,B,best};
}
console.log([run(3,9),run(4,12),run(5,15),run(6,18),run(7,22),run(8,25)]);
```
