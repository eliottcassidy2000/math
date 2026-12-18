# The radius-tip chord: exact Gauss count and a Collatz triangle cutoff

In the quarter-disk picture, the rectangle's two diagonals have identical length, so the radius is R=b. The chord d between the tips (R,0) and (0,R) is x+y=R and has length √2 R. This uses the *outer* chord, distinct from the rounded-octant chord in the [Pell/Young cap](https://github.com/eliottcassidy2000/math/blob/d928023fbfe7e53a33c2b85615c899f39cd79278/research/littlewood-pell-octant-chord-young-cap-chan-pak-144.md). Compare the signed marked steps in the [octant-density calculation](https://github.com/eliottcassidy2000/math/blob/127db08eebb8f35ea43b02ed39850b813028b037/research/first-25-chord-cap-square-sum-signed-collatz-density.md).

## A literal tournament from the half-cap

Put vertices 0,…,R in increasing order, and reverse the arc from i to j for i<j precisely on

    i+j>R,   i²+j²≤R².

This is the ordered half of the chorded staircase. Let C be the number of reversed arcs, and let D=⌊R/√2⌋−⌊R/2⌋ count the additional diagonal cells. The Gauss lattice-point count on the full closed disk is exactly

    N(R)=2R²+2R+1+8C+4D.

Indeed the positive part of one quadrant below or on the chord has R(R−1)/2 cells, the open cap has 2C+D, and axes account for 4R+1. Thus the Gauss discrepancy is a reversal-area discrepancy of this particular tournament encoding, not a count of Hamiltonian paths.

A triple a<t<b is cyclic **iff only its long arc is reversed**. In the ordered list of pairs (a,t),(a,b),(t,b), both sums and sums of squares increase. The chord test is a suffix and the disk test a prefix, so reversal flags form one interval. Of the two cyclic-tournament patterns only 010 is an interval. In particular, a reversed arc between a and b is the long arc of exactly

    max(0, R−a−⌊√(R²−b²)⌋)

directed triangles. The allowable t are precisely ⌊√(R²−b²)⌋ < t ≤ R−a: membership of (a,b) guarantees that this lies strictly between a and b. Thus that reversed arc is in a triangle iff a²+b²>2Ra. Reversing arcs is not the same as creating cycles, even in this geometric model.

## Signed Collatz marks: a sharp role change at three halvings

Suppose a reversed arc's endpoints are distinct odd positives x,y with y=(3x+s)/2^e, s=±1 and e≥1. It can be marked also by x+y=k² if desired; the next assertion does not need that extra square condition.

- For **e=1 or 2**, the ratio of the smaller endpoint a to the larger b exceeds 1/√3. Hence 2a>√(a²+b²), so 2Ra≥a²+b² and the marked cap arc supports **no** triangle.
- For **e≥3**, a/b<√2−1. Hence a²+b²≥2a(a+b)>2Ra, so **every** such cap arc supports triangles.

The inequalities follow directly from the signed step. At e=1 the only small case x=1 either is not an odd-to-odd edge or repeats the vertex; for x≥3 the ratio is at least 3/5. At e=2 the ratio is at least 2/3 for x≥3 and x=1 cannot give distinct odd endpoints. At e≥3 there is no eligible x=1 or x=3, so a/b≤(3+1/5)/8=2/5. These geometric threshold proofs justify the strict cutoff, including integer boundaries.

For instance 9→7 on the plus rail has e=2 and sum 16; it is a reversed arc at R=12 but has no triangles. The archived minus step 1283→481 has e=3 and sum 42²; at R=1440 the formula gives **306** triangles in the radius-tip-chord tournament. This is a position-sensitive transfer from the 1/8-wedge work, not an identification of the two different caps.

## Chan–Pak scope and exact check

[Chan–Pak §6.5](https://www.math.ucla.edu/~pak/papers/DominoPermanent16.pdf#page=17) asks about attaining odd Hamiltonian-path counts, with 7 and 21 conjectured exceptions. The explicit construction here realizes, for example, 3, 9, 19 and 49 at R=6,7,8,9. It gives a reproducible geometric family to search. Counting only C or only the cyclic triples does not give a formula for the Hamiltonian paths in that family. This family does not prove the attainment conjecture or the Gauss circle bound.

```js
function check(R){
 const N=R+1,rev=(a,b)=>a+b>R&&a*a+b*b<=R*R;
 const edge=(a,b)=>a<b?!rev(a,b):a>b&&rev(a,b);
 let C=0,D=0,Q=0,H=0;
 for(let a=0;a<=R;a++)for(let b=0;b<=R;b++)if(a*a+b*b<=R*R)Q+=(a?2:1)*(b?2:1);
 for(let a=0;a<=R;a++){
  if(rev(a,a))D++;
  for(let b=a+1;b<=R;b++)if(rev(a,b)){
   C++;let t=0;
   for(let j=a+1;j<b;j++)t+=+(edge(a,j)&&edge(j,b));
   if(t!==Math.max(0,R-a-Math.floor(Math.sqrt(R*R-b*b))))throw Error("triangle");
   H+=t;
  }
 }
 if(Q!==2*R*R+2*R+1+8*C+4*D)throw Error("disk");
 if(R>15)return;
 const dp=Array.from({length:1<<N},()=>new Float64Array(N));
 for(let i=0;i<N;i++)dp[1<<i][i]=1;
 for(let m=1;m<dp.length;m++)for(let i=0;i<N;i++)if(dp[m][i])
   for(let j=0;j<N;j++)if(!(m>>j&1)&&edge(i,j))dp[m|1<<j][j]+=dp[m][i];
 return [C,H,dp.at(-1).reduce((a,b)=>a+b,0)];
}
if([6,7,8,9,12,15].map(check).join()!=="3,1,3,4,3,9,6,5,19,8,7,49,15,22,2115,27,44,109211")throw Error("path bank");
for(let R=16;R<=60;R++)check(R);
if(1440-481-Math.floor(Math.sqrt(1440**2-1283**2))!==306)throw Error("marked example");
```
