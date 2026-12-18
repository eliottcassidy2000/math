# The radius-tip chord: a Gauss count, square-radius jumps, and a marked tournament

There are two distinct diagonals in the question. Use the origin as circle center, write (u,v) for the on-circle corner of the inscribed rectangle, and set R²=u²+v². The indicated diagonal has length b=R, a=R−u, c=R−v. The new chord d joins the two axis tips and has equation x+y=R and length √2 R. The four-sided region with edges a,b,c,d is the triangle of the two radii minus the inner right triangle with legs u and v. Its area is (R²−uv)/2. One must distinguish this outer chord from the [integer-ended 45° octant chord](https://github.com/eliottcassidy2000/math/blob/d928023fbfe7e53a33c2b85615c899f39cd79278/research/littlewood-pell-octant-chord-young-cap-chan-pak-144.md): that chord ends at (S,S) where S=floor(R/√2), not at the other axis tip.

## The outer chord and the skew Young cap

For integral R the quarter-cap consists of the integer points x,y≥0 with x²+y²≤R² and x+y>R. Each row contains exactly the difference of two downsets: x≤floor(sqrt(R²−y²)) for the circular staircase and x≤R−y for the chord staircase. This is a skew Young diagram with cells indexed by the retained lower-left corners. In the octant, use the unimodular shear (x,y)→(x−y,y); its two downsets are (u+y)²+y²≤R² and u+2y≤R. Here u denotes the sheared coordinate, not the original rectangle side.

Let A count the quarter-cap, C count the same cap with x>y>0, and N be the closed disk's lattice count. Subtract the closed triangle's (R+1)(R+2)/2 points from the quadrant and restore the axis conventions. This gives
```
N = 4A + 2R² + 2R + 1
  = 8C + 4(floor(R/√2)−floor(R/2)) + 2R² + 2R + 1.
```
The second line keeps the diagonal points separate. Thus the normalized quarter-cap discrepancy, A−(π/4−1/2)R²+R/2+1/4, is precisely (N−πR²)/4. This is a transfer identity, not an improved Gauss estimate. Nor does the cell count equal a linear-extension count. For example the points x+y=R+1, x,y≥2 form an antichain of R−2 cells for R≥3. The natural cap poset is not the width-two poset in the previous Pell-endpoint construction.

## The square-sum register has drops exactly at square labels

Let B(R) count the retained points with x>y>0 and x+y a square, as in the [Collatz edge wedge](https://github.com/eliottcassidy2000/math/blob/127db08eebb8f35ea43b02ed39850b813028b037/research/first-25-chord-cap-square-sum-signed-collatz-density.md), but using the actual outer chord d. A fixed pair enters at radius ceil(sqrt(x²+y²)) and leaves at radius x+y. So for positive distinct endpoints the list of possible nonempty intervals is absolutely explicit; the pair with smaller endpoint 1 always has an empty interval at integer radii.

If R is not a square, B(R) cannot decrease. When R=k²≥4, exactly floor((R−1)/2)−1 old edges depart: they are (y,R−y) for 2≤y<R/2. For membership at R−1 use xy≥R, true for every such pair, and false for y=1. They form a matching of nested pairs in the ordered vertex list. New entries at that same radius number O(√R), so the net jump at square radii is −R/2+O(√R).

For the error bound use the slice x+y=j². Its allowed lower y endpoint moves by at most half the change of sqrt((2R²−j⁴)_+) when R−1 is replaced by R, plus O(1) for integer rounding. Put T=2^(1/4)√R. For j≤floor(T)−1, the square-root change is at most (4R)/sqrt(T⁴−j⁴), which is O(R^(1/4)/sqrt(T−j)). The sum is O(√R). At the last slice the bound sqrt(4R) suffices, including tangency. This estimates influx even before imposing the outer chord. Direct values B(R−1)→B(R) include 11→0 at 25, 150→84 at 144, and 8920→7687 at 2500.

The known minus Collatz edge 1283→481, with total 42², makes the distinction tangible. It is present in the strict outer cap precisely at integer radii 1371 through 1763. At 1764 the chord erases it, but there is still an actual Collatz edge: 3·1283−1=8·481. The geometric loss is not a dynamical first descent.

## A concrete Chan–Pak comparison: orient the departing matching

The [tournament spectrum conjecture, Chan–Pak Conjecture 6.2](https://www.math.ucla.edu/~pak/papers/DominoPermanent16.pdf#page=17), concerns directed Hamilton-path counts, not Young cells or linear extensions of arbitrary posets. One explicit transfer from the chord to this counting problem is to start with the transitive tournament on labels 1,…,R and reverse exactly the departing chord edges. Removing the unaffected extreme labels leaves a transitive interior with a nested reversed matching and, when R is even, one central unpaired vertex. This is a defined tournament, not a claim that the undirected cap itself has a tournament orientation forced by geometry.

Let P(k) count ordered partitions of the current tournament into k directed paths, allowing empty paths. Start with P(k)=1 for the empty middle or P(k)=k for the singleton. Adding one outer reversed pair transforms the entire sequence by
```
P_new(k) = k² P(k) + k[P(k+1) − P(k−1)]   (k≥1);
P_new(0)=0.
```
The two outer nodes a,b are extreme in the transitive order, with b→a the one reversed arrow. In separate path slots they must be first and last respectively: k(k−1)P(k). In the same slot in the order a…b, the middle must be nonempty: k[P(k)−P(k−1)]. In order b…a they must be adjacent, so their slot splits into an arbitrary prefix and suffix, giving kP(k+1). Add the three counts. There are floor((R−3)/2) nested pairs. At square radii 9,16,25 the resulting Hamilton counts P(1) are 37, 496479, 4154945718181. This is a concrete chord-to-tournament family, not coverage of all admissible values and not a relationship between the errors in the Gauss circle and tournament spectrum problems.

## Replay

```js
function counts(R){
 let A=0,C=0,N=0,B=0;
 for(let x=-R;x<=R;x++)for(let y=-R;y<=R;y++){
  if(x*x+y*y>R*R)continue;N++;
  if(x<0||y<0||x+y<=R)continue;
  A++;
  if(x>y&&y>0){C++;let t=Math.floor(Math.sqrt(x+y));if(t*t===x+y)B++;}
 }
 if(N!==4*A+2*R*R+2*R+1||
 N!==8*C+4*(Math.floor(R/Math.SQRT2)-Math.floor(R/2))+2*R*R+2*R+1)throw Error(R);
 return B;
}
function H(R){
 let m=Math.floor((R-3)/2),e=(R-3)%2;
 let p=Array.from({length:m+3},(_,k)=>e?BigInt(k):1n);
 for(let j=1;j<=m;j++)p=p.slice(0,-1).map((v,k)=>k?BigInt(k*k)*v+BigInt(k)*(p[k+1]-p[k-1]):0n);
 return p[1];
}
for(let R=1;R<=40;R++)counts(R);
if(counts(24)!==11||counts(25)!==0||counts(143)!==150||counts(144)!==84)throw Error("jumps");
if([9,16,25].map(H).join()!=="37,496479,4154945718181")throw Error("paths");
```
