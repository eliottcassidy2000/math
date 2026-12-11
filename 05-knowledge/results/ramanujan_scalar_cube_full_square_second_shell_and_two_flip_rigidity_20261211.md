# The two-flip shells of the full scalar square code

**PROVED.** Write \(W_r(f)\) for the number of odd coordinate squares of a Boolean table \(f\) on the \(r\)-cube, and identify tables differing by affine functions. Put \(D_r=\binom r2\). For \(r\ge7\), the second positive weight is \((r-1)(r-2)\), attained exactly by two flipped adjacent vertices. For \(r\ge9\), **every** table with \(W_r(f)\le 2D_r\) is affine plus at most two vertex flips. Thus the first four positive weights in that range are
\[
 D_r,\quad 2D_r-2(r-1),\quad 2D_r-2,\quad 2D_r .
\]
The last three correspond to pair distances 1, 2, and at least 3, respectively. This is the full aligned scalar square bank, not the smaller erasure-optimal banks of [Lagrange](lagrange_hadwiger_sharp_robust_scalar_cubes_5_6_20261211.md), nor a generic complex-phase or unmarked tournament invariant.

## Slice rules and the second weight

Split into two \(d=r-1\) dimensional slices. Then
\[
 W_r=W_d(f_0)+W_d(f_1)+|\partial\operatorname{supp}(f_0+f_1)|.
\]
Here the edge boundary counts vertical odd squares. Use the elementary lower bound \(s(d-\log_2 s)\) for a set of size \(s\le2^{d-1}\); an induction gives at most \(s\log_2(s)/2\) internal edges by splitting a coordinate. Concavity permits bounding a whole interval of set sizes by its endpoints. Adding an affine function to the full table does not affect the codeword, and when one slice is affine choose it to be zero and use the smaller of the other support or its complement.

For clarity, the inherited minimum distance and its equality case follow from the same recurrence. Minimums for dimensions 2 to 5 are \(1,2,4,8\): two nonaffine slices cost at least twice the previous minimum, two affine slices at least \(2^{r-2}\) if their sum is nonconstant, and a single nonaffine slice costs the previous minimum plus at least \(r-1\). A quadratic monomial attains \(2^{r-2}\). At \(r=6\), two nonaffine slices or two affine slices of nonaffine total cost at least 16. A single nonaffine slice with support size at least two costs at least \(8+8\), by the boundary bound on the 5-cube. A singleton has \(10+5=15\). For \(r\ge7\) the recurrence gives \(D_r\), with equality only for a single flip modulo affine: if the nonaffine slice is the only one, the boundary is at least \(r-1\), with equality only for a singleton or complement. Both other cases are strictly above \(D_r\).

For the second distance, two nonaffine slices cost at least \(2D_d\) and attain equality only if the slices are identical modulo the common subtraction, each a single flip plus the same affine background. This makes the two vertices adjacent across the splitting coordinate. Two affine slices of nonaffine total cost \(2^{r-2}>2D_d\) for \(r\ge7\).

In the remaining case normalize the affine slice to zero. At \(r=7\), let \(s\) be the support size of the other slice after complementing if needed. If \(s\ge4\), the 6-cube boundary is at least 16, giving \(15+16>30\). If \(s=3\), at most two of the three pairs are edges, and an edge pair shares five squares, a distance-two pair one, and other pairs none. The odd-square count is therefore at least \(3\cdot15-2(2\cdot5+1)=23\); the boundary is at least 14. The cases \(s=1,2\) are the direct one- and two-flip counts. At an induction step \(r\ge8\), if \(s\ge2\) and the slice is a single flip modulo affine, the affine part must be nonconstant, and the boundary is at least \(2^{d-1}-d\), too large to hit \(2D_d\). Otherwise the induction hypothesis gives \(W_d\ge(d-1)(d-2)\), and the boundary is at least \(2(d-1)\), with equality only for an adjacent pair. Their sum is \(2D_d\), as required.

## Rigidity through twice the one-flip weight

At \(r=9\), \(D_8=28\) and the second weight is 42. If both slices are nonaffine and neither a single flip modulo affine, their sum already exceeds 72. If exactly one is a single flip, their weights differ and the boundary is at least 8, so their total is at least 78. If both are single flips, the difference of the affine backgrounds must be constant: otherwise the boundary is at least \(2^7-16\). A constant background difference can be removed by an affine function of the split coordinate. If both slices are affine, a nonaffine total costs \(2^7\).

If exactly one slice is affine, again normalize it to zero and complement the other slice if needed. A nonconstant affine background plus one flipped vertex has boundary at least \(2^7-8\). Apart from these single-flip cosets and affine slices, the nonaffine slice has \(W_8\ge42\). For support size \(s\ge6\), the boundary is greater than 30, by concavity of the bound on \([6,128]\). For \(s=3,4,5\), the maximum internal edge counts are \(2,4,5\), respectively, by the internal-edge bound and integrality. Each pair of flipped vertices shares at most seven squares if adjacent and at most one otherwise. Thus the sliced odd-square counts are at least \(54,52,60\), respectively, and the boundary counts at least \(20,24,30\). All exceed 72 after addition. This leaves only \(s\le2\).

For \(r\ge10\), if both slices are nonaffine and at least one is not a single flip modulo affine, the two weights already total at least \(D_d+d(d-1)-2(d-1)>2D_r\). Two single-flip slices must again have affine backgrounds differing by at most a constant, because adding two flips to a nonconstant affine cut reduces its boundary by at most \(2d\). Two affine slices cannot make a nonaffine total below the threshold. If exactly one slice is nonaffine and has \(W_d\le2D_d\), the induction hypothesis represents it as affine plus at most two flips. Relative to the zero slice its affine part cannot be nonconstant, by the same boundary inequality. Otherwise \(W_d>2D_d\), and smaller support size \(s\ge3\) would have boundary strictly greater than \(2d\) by the bound on \([3,2^{d-1}]\), forcing \(W_r>2D_r\). This completes the induction.

Two single flips share \(r-1,1,0\) square readings at pair distances \(1,2,\ge3\), hence their combined weights as stated. Modulo affine these low-weight representatives are unique (a nonconstant affine difference has \(2^{r-1}\) nonzero vertices). The mechanism is a precise loss accounting for the adjacent-vertex geometry: observing only the number of flipped vertices, rather than their positional distance, cannot determine the scalar check syndrome weight.

Archive inputs: [S62](session62_agent_theme_bridges_20261025/README.md) keeps actual incidence across a wrapped boundary, rather than a rank-only projection; [S134](session134_constructive_spectrum_frontier_20261101/README.md) separates a resource lower bound from the exact order of neighboring counts; [S234](session234_digraphs_20261109/README.md) separates finite strong cores before summing all-order decorations. These are research cues for keeping the boundary term and handling exceptional low ranks, not logical dependencies.

## Replay

Node; 1,979 translated pair checks in dimensions 6–10 and all four-cube tables with one fixed value, which suffices by complementation, check the base and the full pair spectrum.

```js
const C=n=>n*(n-1)/2;
const pop=x=>{let t=0;while(x){x&=x-1;t++}return t};
let trials=0;
for(let r=6;r<=10;r++){
 const sq=[];for(let i=0;i<r;i++)for(let j=i+1;j<r;j++)for(let x=0;x<1<<r;x++)if(!(x&((1<<i)|(1<<j))))sq.push([x,x^(1<<i),x^(1<<j),x^(1<<i)^(1<<j)]);
 for(let y=1;y<1<<r;y++){
  const w=sq.reduce((s,q)=>s+Number(q.includes(0)!==q.includes(y)),0);
  const d=pop(y), expect=2*C(r)-2*(d===1?r-1:d===2?1:0);
  if(w!==expect)throw Error([r,y,w,expect]);trials++;
 }
}
let small=0;
for(let mask=1;mask<(1<<15);mask++){
 let w=0;const get=x=>x===15?0:(mask>>x)&1;
 for(let i=0;i<4;i++)for(let j=i+1;j<4;j++)for(let x=0;x<16;x++)if(!(x&((1<<i)|(1<<j))))w+=get(x)^get(x^(1<<i))^get(x^(1<<j))^get(x^(1<<i)^(1<<j));
 if(w&&w<4)throw Error('base');small++;
}
console.log({trials,small});
```
