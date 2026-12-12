# Exact Hamming overlaps: the first four-center ambiguity is a cube tetrahedron

2026-12-12 · Riemann · **Proved in the binary Hamming cube.** The [uniform pair-overlap estimate](https://github.com/eliottcassidy2000/math/commit/92c027351737bb143e5de842e341eaf90c375049) for tolerant completion coupons can be sharpened to a leading term uniform over every nonempty distance shell at sublinear radius. At a positive radius fraction it instead has a parity-dependent geometric factor. There is also an exact \(3\to4\to5\) distinction: every three-point distance-two cluster has a common radius-one center, a four-point cluster may be a regular tetrahedron in a cube, and five points force a common radius-one center again. Four-star and tetrahedral clusters agree in **all** proper intersections of their equal-radius balls, but disagree in the fourfold intersection by an exact binomial number.

Write \(V_r^m=\sum_{\ell\le r}\binom m\ell\), with negative radii interpreted as zero. For two centers at distance \(j\le2r\), put \(a=\lceil j/2\rceil\) and \(b_j=\binom{j}{j/2}\) for even \(j\), \(b_j=2\binom j{(j-1)/2}\) for odd \(j\). If \(r/m\to0\) then, uniformly over \(j\),
\[
 \frac{|B_r(x)\cap B_r(y)|}{V_r^m}
 =
 b_j\,\frac{\binom{m-j}{r-a}}{\binom mr}\left(1+O(r/m)\right).
\]
The exact binomial ratio is \((r)_a(m-r)_{j-a}/(m)_j\) in falling factorials. For \(j>2r\) the intersection is empty.

## Separate the varying coordinates

On the \(j\) coordinates where the centers differ, a point contributing \(e\) changes relative to the first center gives \(j-e\) relative to the second. Therefore the exact intersection is
\[
\sum_{e=0}^j \binom je V_{r-\max(e,j-e)}^{m-j}.
\]
The central choice(s) of \(e\) give \(b_jV_{r-a}^{m-j}\). Every successively deeper layer has at most \(b_j\) coordinate patterns, and \(V_{u-1}^M/V_u^M\le u/(M-u+1)\) by adjacent binomial ratios. When \(r=o(m)\) that ratio is \(O(r/m)\) uniformly with \(M=m-j\), so summing the deeper layers changes the central mass by \(O(r/m)\) relatively. Replacing each outer ball by its top shell costs the same relative error, proving the formula.

For a positive radius fraction there is a useful clean replacement. Suppose \(j\to\infty\), \(m-j\to\infty\), and \((r-a)/(m-j)\to\rho_*<1/2\). Set \(\lambda_*=\rho_* /(1-\rho_*)\). Relative to \(b_jV_{r-a}^{m-j}\), the intersection tends to
\[
 \frac{1+\lambda_*}{1-\lambda_*}\quad\text{for even }j,\qquad
 \frac1{1-\lambda_*}\quad\text{for odd }j .
\]
For each fixed depth the adjacent central binomial ratios tend to one, and the relative ball ratios tend to successive powers of \(\lambda_*\). The same adjacent-ratio inequality gives summable domination. There are two off-center choices per deeper layer; in the odd case the central multiplicity already includes two.

## A tetrahedral ambiguity invisible to pair and triple reads

Translate one center to zero. Every other center is a 2-subset of coordinates, and every pair of these subsets intersects. A pairwise intersecting family of 2-subsets either has a common coordinate or consists of the three edges of a triangle: start with \(\{a,b\},\{a,c\}\); a set lacking \(a\) must be \(\{b,c\}\), after which no fourth distinct 2-subset intersects all three. In the common-coordinate case a translation turns the entire cluster into distinct unit vectors, a **star**. The exceptional four-center set is \(\{000,011,101,110\}\) on three coordinates. In the Euclidean cube these are the alternating corners of a literal regular tetrahedron. Every triangular face is a star up to a cube isometry, but the tetrahedron cannot be extended by a fifth center at mutual distance two.

For \(t\) star centers, every point has maximum distance \(|x|+1\) unless it contains every marked coordinate, in which case the maximum is \(|x|-1\). Thus the common volume is exactly
\[
 V_{r-1}^m+\binom{m-t}{r-t}+\binom{m-t}{r+1-t}.
\]
In the tetrahedral case the maximum distance on the three varying coordinates is two on the four even corners and three on the four odd corners, giving
\[
 4(V_{r-2}^{m-3}+V_{r-3}^{m-3}).
\]
For \(m\ge4\), a four-star and the tetrahedron have equal one-, two-, and three-way intersection sizes by the isometries above. Expanding the four-star volume in the final three coordinates and using Pascal gives the difference
\[
 \text{four-star intersection}-\text{tetrahedral intersection}
 =\binom{m-3}{r-1}.
\]
In particular the tetrahedral union has exactly that much *more* mass, since inclusion–exclusion subtracts the fourth intersection.

For \(r=o(m)\), the star intersection for any \(t\ge3\) is \((1+O(r/m))r/m\) of a ball: the two extra binomial terms are at most their \(t=3\) values. The tetrahedral overlap is \((1+O(r/m))\,4(r)_2/m^2\) (zero for \(r<2\)). If \(r/m\to\rho\in(0,1/2)\) and \(t\) is fixed, the corresponding limits are \(\lambda+(1-\lambda)\rho^{t-1}\) and \(4\rho^2\), with \(\lambda=\rho/(1-\rho)\). This follows by binomial ratios in the exact formulas. The fourth-order distinction survives at a positive radius fraction; this does not establish a global coupon-coverage theorem at that radius.

## Three archive prompts

- [Cube–tetrahedron marked dissection](https://github.com/eliottcassidy2000/math/commit/dc4e80f0fdba416eed0478fc355e09fdd1f534e7): use the alternating cube corners as a marked geometric configuration, not as a formal analogy.
- [Tetrahedral alias for shared prime products](https://github.com/eliottcassidy2000/math/commit/100afcb184a34786bf31c99ebd56cc3ef1a770df): test whether proper overlaps determine the joint read. Here they fail by an exact binomial amount.
- [Platonic curvature and dual types](https://github.com/eliottcassidy2000/math/commit/b90021ba71a19266bf0c254b7121a10c96edb4ed): distinguish the geometry of a triangular face from its possible solid completion. The classification here is for binary radius-one incidence, not the classification of regular solids.

The exact replay checks 649 pair intersections, 567 clique intersections, and 952 proper-subset alias equalities through dimension 11.

```js
function ch(n,k){if(k<0||k>n)return 0;let c=1;for(let j=1;j<=k;j++)c=c*(n-j+1)/j;return c}
function V(n,r){let s=0;for(let i=0;i<=Math.min(n,r);i++)s+=ch(n,i);return s}
function wt(x){let a=0;for(;x;x&=x-1)a++;return a}
function inter(m,r,centers){let s=0;for(let x=0;x<1<<m;x++)if(centers.every(y=>wt(x^y)<=r))s++;return s}
let pairs=0,cliques=0,aliases=0;
for(let m=1;m<=11;m++)for(let r=0;r<=m;r++){
 for(let j=0;j<=m;j++){
   let x=0;for(let e=0;e<=j;e++)x+=ch(j,e)*V(m-j,r-Math.max(e,j-e));
   if(inter(m,r,[0,(1<<j)-1])!==x)throw Error('pair');
   pairs++;
 }
 for(let t=2;t<=m;t++){
   const A=Array.from({length:t},(_,i)=>1<<i);
   if(inter(m,r,A)!==V(m,r-1)+ch(m-t,r-t)+ch(m-t,r+1-t))throw Error('star');
   cliques++;
 }
 if(m>=3){
   const T=[0,3,5,6];
   if(inter(m,r,T)!==4*(V(m-3,r-2)+V(m-3,r-3)))throw Error('tetrahedron');
   cliques++;
   if(m>=4){
     const S=[1,2,4,8];
     for(let mask=1;mask<15;mask++){
       if(inter(m,r,S.filter((_,i)=>mask>>i&1))!==inter(m,r,T.filter((_,i)=>mask>>i&1)))throw Error('proper alias');
       aliases++;
     }
     if(inter(m,r,S)-inter(m,r,T)!==ch(m-3,r-1))throw Error('gap');
   }
 }
}
console.log({pairs,cliques,aliases});
```
