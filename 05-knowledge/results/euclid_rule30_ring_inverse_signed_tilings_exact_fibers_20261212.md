# Rule 30: an exact signed tiling dictionary for rare periodic-row fibers

Here "row" means an arbitrary binary output on the labeled n-ring after one Rule 30 step, not the center column or the expanding cone from a single seed. The result gives exact preimage counts, weighted counts by number of zeros, and an exponential rate for exceptional rows.

## The complete dictionary

Read an output row cyclically **right to left**. For a mixed row (both bits present), try to tile the cycle by words

    b 0^k 11,   b in {0,1}, k≥0.

If no tiling exists the row has exactly one predecessor. If one exists, it is unique as a set of marked starts on the labeled ring. An even number of b=0 starts gives exactly two predecessors; odd gives none. The all-zero row always has two predecessors. The all-one row has three predecessors if 3 divides n, none otherwise. Four never occur, for any positive width, including the cyclic widths 1 and 2.

## Two trajectories, a six-state signed matrix

Rule 30 is y_i=x_(i−1) XOR (x_i OR x_(i+1)). For fixed y_i and state (x_i,x_(i+1)), the inverse scan sends the state to (x_(i−1),x_i). Encode states 00,01,10,11 as 0,1,2,3. The two transition maps are

    f0 = (0,2,3,3),    f1 = (2,0,1,1).

A predecessor on the ring is a fixed point of the full-word map at a chosen cut. After a zero the image lies in {0,2,3}; either next bit merges states 2 and 3. For a mixed cyclic row choose a cut with a zero before the last step, so the full map has rank at most two. Such a finite map has either two fixed points, one fixed point, or one 2-cycle. An invariant unordered pair therefore exists exactly in the first and third cases, uniquely. In the first case it is fixed pointwise, in the third it is swapped. The all-one case comes from the 3-cycle of f1 on {0,1,2}. The all-zero map has fixed points 0 and 3 only.

Track the unordered pair of distinct states, throwing away any trajectory when they merge. Every nonconstant cyclic path visits pair 01 in state-index notation, then takes these steps:

    01 --b--> 02 --0^k--> 02 or 03 --1--> 12 --1--> 01.

For the 0-run, its first zero takes 02 to 03, and later zeros stay there. The only remaining closed path is the zero loop at 03. On each tile, the orientation between the two named states is reversed exactly if b=0: the first edge has sign (−1)^b, the edge into 12 has sign −1, and the others have sign +1. A unique unordered invariant pair gives a unique cyclic path and hence unique marked tile starts. This also explains why an unlabeled cyclic tiling loses information: swapping a pair on return does not yield any one-period predecessor, even though it yields a lift at twice the period.

## Exact polynomials by zero count

Let x record zero cells. Let U_n(x) and V_n(x) be the nth power sums of the three roots of

    λ³ − x λ² − (x+1),     λ³ − x λ² − (1−x),

respectively. These are the unsigned and signed pair-return traces. To see the determinants directly, the recurrent states are 01,02,03,12. In the unsigned determinant det(I−zM), the zero-loop contributes −xz and the three-step return −(x+1)z³. The four-step return cancels the product of the disjoint zero-loop and three-step return. For the signed determinant the three-step coefficient becomes 1−x by the tile sign (the same fourth-degree cancellation holds). The discarded states have no closed walks. This is a trace over labeled rows, not a count of necklaces.

Writing I=1_(3 divides n), the zero-count polynomials for exactly 0, 2, and 3 predecessors are

    N0(x) = (U_n(x)−V_n(x))/2 + 1−I,
    N2(x) = (U_n(x)+V_n(x))/2 − 3I,
    N3(x) = I.

The remaining polynomial N1 is (1+x)^n minus these three. The all-one row explains the adjustments: a 3-point fiber determines three unordered fixed pairs, and an absent all-one row has no swapped pair. At x=1, V_n=1. If S_n=U_n(1), then S_1,S_2,S_3=1,1,7 and S_n=S_(n−1)+2S_(n−3) for n≥4. Thus the number of all exceptional rows is S_n+2−3I and the number outside the image is (S_n+1)/2−I.

## Exceptional rows have a different zero density

Let ρ be the positive root of ρ³−ρ²−2=0 (1.6956207695...). The exceptional probability under uniform labeled outputs is asymptotic to (ρ/2)^n. The other two unsigned roots have modulus below ρ, and the signed roots at x=1 are 1,0,0. For a uniform missing row, or a uniform two-predecessor row, the zero count Z_n obeys

    (Z_n−pn)/sqrt(n)  ->  Normal(0, v),
    p=0.4366279574...,   v=0.3069651598....

For an explicit derivation, let ρ(t) be the dominant root at x=e^t near t=0. Its defining equation is the tile-weight sum Σ_{b,k} e^(t Z)/ρ(t)^L=1, with L=k+3 and Z=k+1_(b=0). At t=0 this gives k geometric with ratio 1/ρ and b a fair bit, independently. Differentiating yields p=E(Z)/E(L) and v=Var(Z−pL)/E(L)>0. The dominant unsigned root then gives the Gaussian characteristic function by expanding log ρ(t) through order two at t=i u/sqrt(n); the signed trace, all-one corrections, and other unsigned roots decay exponentially relative to the dominant term in a neighborhood of zero.

Archive comparison: the [March reversible tiling walk](https://github.com/eliottcassidy2000/math/commit/25d02ff6719a250cf8a0010a96881237a36502bc) and [Euler's marked palette octagons](https://github.com/eliottcassidy2000/math/blob/5c81502fc727ac4a882790cb8956149dfad0ad59/05-knowledge/results/euler_erdos151_optimal_225_palette_cycles_and_phase_hamming_geometry_20261212.md) suggested keeping the exact mark around a closed walk. The relevant mark here is the permutation of two trajectories, not an edge-color change and not a tournament isomorphism. The count concerns periodic one-step rows only; it makes no claim about Rule 30 seed statistics or center randomness.

## Exact replay

Compare literal periodic Rule 30, the four-state inverse scan, the cyclic tiling, and the weighted formulas for all widths through 12.

```js

const F=[[0,2,3,3],[2,0,1,1]], f=(a,b,c)=>a^(b|c), pc=n=>{let s=0;for(;n;n&=n-1)s++;return s;};
function trace(n,x,c){
 let a=x,b=x*x,d=x*x*x+3n*c;
 if(n<4)return [a,b,d][n-1];
 for(let i=4;i<=n;i++)[a,b,d]=[b,d,x*d+c*a];
 return d;
}
const tab=[];
for(let n=1;n<=12;n++){
 const N=1<<n, fiber=new Uint8Array(N), hist=[0,0,0,0];
 for(let X=0;X<N;X++){
  let Y=0;for(let i=0;i<n;i++)Y|=f(X>>((i+n-1)%n)&1,X>>i&1,X>>((i+1)%n)&1)<<i;
  fiber[Y]++;
 }
 for(let Y=0;Y<N;Y++){
  let count=0;
  for(let i=0;i<4;i++){let a=i;for(let j=n-1;j>=0;j--)a=F[Y>>j&1][a];if(a===i)count++;}
  if(count!==fiber[Y]||count>3)throw Error("literal");
  hist[count]++;
  if(Y===0||Y===N-1)continue;
  let tilings=0,even=false;
  for(let i=0;i<n;i++){
   let h=0,t=0,ok=true;
   const y=j=>(Y>>((i-j+2*n)%n))&1;
   while(h<n){
    t^=!y(h++);
    while(h<n&&!y(h))h++;
    if(h+1>=n||!y(h)||!y(h+1)){ok=false;break;}
    h+=2;
   }
   if(ok){if(tilings&&even!==(t===0))throw Error("bad sign");tilings++;even=t===0;}
  }
  if(fiber[Y]!==(!tilings?1:even?2:0))throw Error("tiling");
 }
 for(const x0 of [-1,0,1,2,3]){
  const x=BigInt(x0), H=Array(4).fill(0n), I=BigInt(n%3===0);
  for(let Y=0;Y<N;Y++)H[fiber[Y]]+=x**BigInt(n-pc(Y));
  const U=trace(n,x,x+1n), W=trace(n,x,1n-x);
  const h0=(U-W)/2n+1n-I,h2=(U+W)/2n-3n*I;
  if(H[0]!==h0||H[2]!==h2||H[3]!==I||H[1]!== (1n+x)**BigInt(n)-h0-h2-I)throw Error("trace");
 }
 tab.push(hist);
}
console.log(tab);

```
