# Exact graph rank for two-band Pascal phase registers

The [phase-resolved Gilbreath collar](https://github.com/eliottcassidy2000/math/blob/a89a0df39b5bf3f69d0b35ce66b3a7187bdb6cd6/research/heraclitus-gilbreath-phase-resolved-pascal-cell-overlap.md) keeps, in each view at a cell (s,d), any of X, Y, X+Y allowed by the named phase and its retained low mask. Pairwise overlap bounds can miss relations involving three or more cells. On any sublist whose offsets s−d belong to two adjacent integers there is an exact **ordinary graph** calculation of the uncropped span, even if depths are skipped.

## Contraction to a boundary map

Let s−d ∈ {u,u+1}, where u is fixed on the sublist. As in the [shared degree envelope](https://github.com/eliottcassidy2000/math/blob/6ef3479a8d3d07d56a1ca1e4ac2b52bb4900b0d8/research/gilbreath-prime2-single-global-dyadic-carry-charge.md), write X=x^(d−s)(1+x)^s and Y=x⁻¹X. Multiply every row by x^(u+2), put y=1+x, and, if necessary, divide by the common y^min(s). These operations are injective in the rational-function space. Using the original exponent labels before the common shift, the rows are the following graph columns:

    offset      X           Y           X+Y
    u           s — s+2     s — s+1     s+1 — s+2
    u+1         s — s+1     s — *       s+1 — *

Here * is a common extra vertex whose coordinate is omitted. This follows from x=y+1 and x²=y²+1 in characteristic two: before the common y shift, the first line is y^s times (x²,x,x²+x), the second y^s times (x,1,x+1). The special vertex denotes an actual one-monomial row; it is not a physical boundary slot of the low register.

For each bank, read only its usable generators. A two-term row is the incidence column of its edge. A one-term row is the incidence column of an edge to the omitted vertex. Omitting this coordinate does not change incidence rank: all columns have even total parity, so it is determined by the other coordinates. The exact uncropped rank is therefore the number of vertices minus the number of connected components, including the extra vertex if it is used. Equivalently it is the number of successful unions. Identical edge columns and every graph cycle contribute no new direction. Physical cropping still only gives an upper bound, and selecting a generator by a nonzero low mask does not mean its exact tensor coefficient survives summation.

Run the graph separately in each view; retain the required bounds of 3,932 per view and 11,797 in total from the phase-resolved calculation. For more than two adjacent offsets, a partition into sublists gives an upper bound by summing their graph ranks, but the graph formula is not asserted for the entire unpartitioned register. The offset mark matters: the same symbol X can be a length-two edge on one band and a length-one edge on the next.

## A cycle missed by the neighboring intersections

Use three consecutive unit-diagonal cells with origins i−1,i,i+1 and offset u. In the odd bank choose respectively X+Y, X, and the span of X and X+Y. The graph edges are

    i — i+1;  i — i+2;  i+1 — i+3 and i+2 — i+3.

They form a four-cycle. Consecutive cell spans intersect trivially: the first two lines differ, and the middle X uses coordinate i while the final span does not. The neighboring-overlap bound is four; the graph rank is three. As an abstract phase-register fixture these selections come from nonwrapped phase 10, nonwrapped phase 00, and both such phases in the last cell. The corresponding even and mixed ranks per isolated block are three and two. Repeat 983 copies on disjoint index intervals, and add 1,967 separated nonwrapped phase 11 cells with no odd generator: the adjacent phase check pays at least 3,932 in all banks and at least 11,797 in total, but the exact odd rank is 2,949. This uses independently prescribed allowed masks. It does **not** claim those masks can be positioned along a common physical route or realized by primes.

The distinction parallels the shared-index tensor calculation in the [endpoint contraction note](https://github.com/eliottcassidy2000/math/blob/3ae6f4a8303777d90882337a54754ae3a591cfdc/research/lonely-runner-p31-kleene-and-integer-tensor-endpoint-orbit.md): the basis index has to remain named across all copies. Here the graph detects cancellations of row directions, not cancellation-free path growth. This is a finite binary rank calculation, not a claim about an absolute shtuka.

## Check

The replay compares ordinary binary elimination with successful unions on 16,384 mixed-offset selections. It also tests the four-cycle directly.

```js
console.log((()=>{
function rows(s,d,u){
 const t=s-d-u;
 const e=(i,j)=>[s+i,s+j],p=i=>[s+i,-1];
 return t===0?[e(0,2),e(0,1),e(1,2)]:[e(0,1),p(0),p(1)];
}
function gr(G){
 const P=new Map(),root=i=>{if(!P.has(i))P.set(i,i);while(P.get(i)!==i)i=P.get(i);return i};
 let n=0;for(const [a,b] of G){const x=root(a),y=root(b);if(x!==y){P.set(x,y);n++}}return n;
}
function exact(A){
 let Q=[],c=0;
 for(let v of A)while(v){const a=v.toString(2).length-1;if(Q[a])v^=Q[a];else{Q[a]=v;c++;break}}
 return c;
}
let seed=12345;const rng=n=>{seed=(Math.imul(seed,1664525)+1013904223)>>>0;return (seed>>>16)%n};
let tested=0;
for(let k=0;k<16384;k++){
 const E=[],V=[];
 for(let d=0;d<16;d++){
  const eps=rng(2),s=d+eps;
  const X=(eps?3n:5n)<<BigInt(s),Y=(eps?1n:3n)<<BigInt(s),R=rows(s,d,0);
  for(let j=0;j<3;j++)if(rng(2)){E.push(R[j]);V.push([X,Y,X^Y][j]);}
 }
 if(exact(V)!==gr(E))throw Error("graph rank");tested++;
}
const C=[[1,2],[1,3],[2,4],[3,4]];
if(gr(C)!==3||gr(C.slice(0,3))!==3)throw Error("four-cycle");
return {tested,fixtureRank:gr(C)};
})())
```
