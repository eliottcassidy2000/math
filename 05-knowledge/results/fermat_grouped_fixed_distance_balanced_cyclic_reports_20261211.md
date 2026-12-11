# The exact fixed budget for group-valued reports, by balanced cyclic windows

**Status:** proved for any nontrivial finite group, with complete local-orbit reports and any chosen supports of the permitted size. For widths at least three, an optimal bank uses only cyclic intervals. Repetitions are allowed unless stated. This is not a claim about an arbitrary raw polynomial coefficient, a prescribed simplex-contact alphabet, or adaptive budgets with several lies.

[Hadamard's adaptive one-lie result](https://github.com/eliottcassidy2000/math/commit/f5fc9ce212521583a9135eae36b4f25d6b51398a) starts from a group-valued register and a report on up to r coordinates of its labels modulo simultaneous left multiplication. Here supports have to be fixed before reading. The physical restrictions in [Hardy's two-palette distance theorem](https://github.com/eliottcassidy2000/math/commit/b62a7d080a38e24fcab61f7d7087556c5fc24b4e) and [Nemenyi's separated simplex masks](https://github.com/eliottcassidy2000/math/commit/23f68a5e6838cfa9df8252ec11dce036dad5c657) are different models; the cyclic construction does not bypass them.

## Exact budget and why it ignores the label alphabet

For c>=2 coordinates, width 2<=r<=c, and required minimum distance d>=1 between distinct global orbits, the minimum size of a fixed bank is

    ceil((c−1)/(r−1)),     d=1;
    ceil(dc/r),           d>=2.

An arbitrary mixture of f wrong replies and s known erasures is correctable exactly when d>=2f+s+1. In particular one lie and no erasures costs exactly ceil(3c/r) fixed reports, to compare with the adaptive ceil(2c/r)+1 for r>=3.

For two tuples x,y put z_i=y_i x_i^(-1) in the given order. A complete local-orbit report on a support S agrees for the two tuples exactly when z is constant on S. If z is not globally constant, coarsen the partition into its values to a nontrivial two-color cut. Every report crossing the cut distinguishes the tuples. Conversely a two-color cut itself is realized by taking x constant and assigning two distinct group elements to y. Therefore the exact code distance equals the minimum number of supports crossing a nontrivial cut, with multiplicity. No commutativity, involution, or choice of two-element subgroup is involved. Equivalently the register is recoverable after f wrong and s erased reports exactly under the usual Hamming distance inequality: compare two possible codewords after erasing s disagreement coordinates, and split any remaining <=2f discrepancies between the explanations.

For d>=2, singleton cuts give d incidences at every coordinate; one report has at most r incidences. This proves the lower bound. For d=1 the cut condition is connectivity; a set of up to r can reduce the component count by at most r−1. The bound is achieved by putting one common root in every group and partitioning the other c−1 coordinates into sets of at most r−1. In fact the same d=1 bound holds if the only allowed supports are cyclic intervals of **exact** width r: a connected chain of intervals advances by r−1 at a time; adjust the final start downward just enough for the last interval to end at the last coordinate.

## Balanced windows, r>=3 and d>=2

Put the coordinates on a circle, let N=ceil(dc/r), and at start i use the cyclic window of r consecutive coordinates with multiplicity

    b_i = floor((i+1)N/c)−floor(iN/c).

Every consecutive run of l starts has total weight at least floor(lN/c), also across the seam since b_i is c-periodic. In particular every coordinate is in at least floor(rN/c)>=d windows.

Consider a nonconstant two-coloring, decomposed into maximal consecutive monochromatic runs. If any run has fewer than r coordinates, every window containing any one vertex in that run is cut, proving the required lower bound. Otherwise all runs have length >=r. Each transition is crossed by at least floor((r−1)N/c) windows, since the set of starts crossing that transition consists of r−1 consecutive positions. Windows counted at distinct transitions are disjoint: an r-window cannot contain two transitions separated by a run of length >=r. There are at least two transitions, so the cut size is at least

    2 floor((r−1)N/c) >= 2 floor(2d/3) >= d.

The last inequality is for integers d>=2. This proves optimality, even with the physical restriction to cyclic intervals (when each such interval returns its complete gauge orbit). If r<c and 2<=d<=r, N<=c and b_i is zero or one; the construction already has **no repeated supports**.

A broader recurrence is useful: any bank of length-r cyclic windows with minimum coordinate degree delta and minimum transition coverage tau has minimum cut at least min(delta,2tau). Balanced windows are a way to force this bound to equal the singleton bound. They are not a proof for arbitrary arc states where the complete local gauge orbit cannot actually be read.

## Width two

Use floor(d/2) copies of the coordinate cycle (for c=2 the two edges are counted in parallel). For odd d>=3 add a covering antipodal bank: if c=2k, use the k opposite pairs; if c=2k+1, use the k+1 pairs (i,i+k), 0<=i<=k. This uses exactly ceil(dc/2) pairs. A cut with at least four transitions already sees >=d edges of the repeated cycle. A two-transition cut is an interval against its complement. The shorter interval has at most floor(c/2) vertices and cannot contain both ends of an antipodal pair. Since every coordinate is covered by the extra bank, it crosses such a cut. Even d needs no extra bank. This part uses chords, and does not contradict lower bounds for pair reports confined to a physical cactus.

## Replay

All 728 choices with c<=14, every legal width, and d<=8; exact minima over all 1,572,152 nontrivial cuts up to complementation. Tests also verify the absence of repetitions in the stated regime.

```js
function bank(c,r,d){
 if(d===1){let E=[];for(let i=1;i<c;i+=r-1){let M=1;for(let j=i;j<Math.min(i+r-1,c);j++)M|=1<<j;E.push(M);}return E;}
 let E=[];
 if(r===2){
  for(let j=0;j<Math.floor(d/2);j++)for(let i=0;i<c;i++)E.push((1<<i)|(1<<((i+1)%c)));
  if(d%2===1){let k=Math.floor(c/2);for(let i=0;i<Math.ceil(c/2);i++)E.push((1<<i)|(1<<(i+k)));}
 }else{
  let N=Math.ceil(d*c/r);
  for(let i=0;i<c;i++){
   let M=0;for(let j=0;j<r;j++)M|=1<<((i+j)%c);
   for(let j=Math.floor(i*N/c);j<Math.floor((i+1)*N/c);j++)E.push(M);
  }
 }
 return E;
}
let designs=0,cuts=0;
for(let c=2;c<=14;c++)for(let r=2;r<=c;r++)for(let d=1;d<=8;d++){
 let E=bank(c,r,d), expected=d===1?Math.ceil((c-1)/(r-1)):Math.ceil(d*c/r);
 if(E.length!==expected)throw Error("budget");
 if(r>=3&&r<c&&d>=2&&d<=r&&new Set(E).size!==E.length)throw Error("repeat");
 let min=Infinity;
 for(let A=1;A<(1<<c)-1;A+=2){
  let t=0;for(const S of E){let x=S&A;if(x!==0&&x!==S)t++;}
  min=Math.min(min,t);cuts++;
 }
 if(min!==d)throw Error([c,r,d,min]); designs++;
}
console.log({designs,cuts});
```
