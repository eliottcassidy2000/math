# Exact full high-row rank across skipped Gilbreath depths

The [global carry argument](https://github.com/eliottcassidy2000/math/blob/6ef3479a8d3d07d56a1ca1e4ac2b52bb4900b0d8/research/gilbreath-prime2-single-global-dyadic-carry-charge.md) charges a contiguous run of depths exactly. Across arbitrarily many holes there is still an exact uncropped rank algorithm, using only four integer coordinates per run. One missing depth can pass a dependency back across an earlier run even when **all pairs of run spaces intersect trivially**.

## Run spaces

Use y=1+x over F₂ and the full rows x^(j−s)y^s for j=d,d−1. Physical sublists have s,d nondecreasing and every later offset s−d at most one larger than any earlier offset. Split at jumps of at least two in d. For a run with first origin S and first depth b, set D to its last depth, m=min(d−s−1) over that run, and a=m+S. The contiguous law gives its full span
     
    V = x^m y^S · polynomials of degree at most D−a.

This follows from the common divisor and equality of dimensions in the contiguous law. In particular a is b−1 or b−2. All degrees [a,D] occur as monic basis degrees, e.g. by multiplying the common factor by powers of x. Fractional-looking expressions are just elements of F₂(x) if exponents are negative. A common factor makes all the computations polynomial.

When appending a run, all its basis degrees exceed the earlier maximum except possibly a single degree: a=D_previous. Only in that case test whether g=x^m y^S is in the earlier sum, subtracting one from the rank increment if it is. Gaps of at least two missing depths force no test.

## Exact backward test

Write the current target as t=x^u y^v, initially g. Run R=(m,S,a,D), scanned right to left, has v≥S. Also u≥m−1 for every earlier run, by the physical offset condition applied at cells attaining the two minima.

* If deg(t)>D, reject. If deg(t)<a, skip the run. The latter is valid because the previous maximum is ≤a, and any nonzero term from R has degree ≥a. The only possible above-target cancellation is at degree a with the preceding sum; it is handled by the common-generator observation below.
* When a≤deg(t)≤D and u≥m, accept: t is in R.
* Otherwise u=m−1. The difference t−x^u y^S lies in R: y^(v−S)−1 is divisible by x, and neither term has degree exceeding D. Replace t by x^u y^S and continue.

For the skip and reduction steps the input to the earlier sum has degree <a. To prove they are equivalences, let p be a target of degree <a. In a representation p=w+z with w in R and z in the earlier sum, either w=0 or both w,z have degree a (because the earlier last degree is at most a). There is just one degree-a monic element of R, x^m y^S. When the preceding maximum is a, that same element is in the preceding run: its origin is at most S, its minimum exponent is at most u+1≤m (for reduction u=m−1; for skipping u+v<a with v≥S also forces u=m−1), and its top degree is a. Therefore w can be absorbed into the earlier sum. This proves the scan by induction, with a nonzero target rejected if no runs remain. The algorithm takes O(number of cells + number of runs²) integer operations, independent of skipped depth spans.

## Three-run witness

Raw (E,c) at width 4: (28,5), (37,7), (40,10), (48,18), (50,20). Every increment obeys 0≤Δc≤ΔE. The (S,m,D) triples are (1,5,7), (1,7,10), (4,6,12). Their spaces have dimensions 2,3,3, with pairwise intersection zero by the degree of the least common factor. But x⁶y⁴−x⁶y belongs to run two and x⁶y belongs to run one. So the union has rank 7, not 8. The three offsets are −8, −7 and −6; the [two-band incidence graph](https://github.com/eliottcassidy2000/math/blob/9be703a462fd3a441e60899e0ade55764c436608/research/gilbreath-prime2-phase-register-two-band-graph-rank.md) is a complementary exact tool that also respects selective phase masks, unlike the full-row test here.


## Exact low-mask test for one high circuit

A contemporaneous [linear-time stack](https://github.com/eliottcassidy2000/math/blob/4f61e1e0beaf86b206c6a2cdae4b61bc4ae1955e/research/gilbreath-prime2-skipped-bands-exact-rank-stack.md) is preferable for unmarked rank at scale. The backward derivation above exposes the actual circuit vectors needed for the following marked test.

Let H_i be the high-row spaces before restrictions, H the common ambient high space, and L the common low space. Suppose the kernel of the summation map from ⊕H_i to H is one-dimensional, with generator (h_i). For arbitrary coupled marked spaces M_i ⊂ H_i ⊗ L (not necessarily tensor products), define the low slice W_i(h_i)={w∈L : h_i⊗w∈M_i}. If h_i=0, this convention gives all of L. Then the **exact rank saving** when combining the M_i, compared to summing their separate dimensions, is dim(⋂W_i(h_i)). Indeed tensoring the high summation map with L yields kernel consisting just of (h_i⊗w)_i; intersecting with ⊕M_i imposes the stated slices. The test is applied separately to each view; if cropping introduces new high relations, the one-dimensional-kernel hypothesis has to be checked again.

In the three-run witness the high circuit vectors are x⁶y, x⁶(y⁴+y), and x⁶y⁴, in run order. Take L with basis a,b,c and independently use product masks W_1=span(a,b), W_2=span(b,c), W_3=span(a,c). Every pair of low masks shares a line, but all three together share zero, so the high refund disappears altogether: the marked sum has dimension 16, not 14. Taking every W_i=span(a,b) instead makes the saving exactly 2. These are synthetic mask tests, not realizability claims for the low selectors of actual primes.

## Scope

This is exact before cropping and when both high rows are included. It upper-bounds the rank after restrictions, not necessarily sharply. Keep the [marked low-address sharing](https://github.com/eliottcassidy2000/math/blob/472554d5025cedc9c1bfbbdf19a8ad1181f4e74c/research/hardy-gilbreath-three-view-nondyadic-low-address-mergers.md) separate until evaluated on the actual joint register. The next useful test is whether the replacement relation is present with matching low masks in each physical view, not just in the full high span. No assertion about consecutive-prime route realizability.

Atlas antecedents: [charged template changes](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/gilbreath-rank-paid-template-jumps.md) and [aligned/shifted dyadic interval banks](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/gilbreath-dyadic-carry-bank-interval-isoperimetry.md). The former removes redundant templates in a different quotient; here the removal is exact in the uncropped span.

## Replay

Compare the run scan against independent bit-matrix elimination on 300,000 generated physical walks, including 808 nonlocal refunds. The hand witness is tested separately.

```js
function rank(cells){
 const R=[];
 for(const [s,d] of cells){let r=R.at(-1);if(!r||d>r.D+1){r={S:s,b:d,D:d,m:d-s-1};R.push(r)}r.D=d;r.m=Math.min(r.m,d-s-1)}
 let total=0, nonlocal=0, paid=0,free=0;
 for(let i=0;i<R.length;i++){
  let {m,S,D}=R[i],a=m+S;
  total+=D-a+1;
  if(!i||a>R[i-1].D)continue;
  for(let j=i-1;j>=0;j--){
   let r=R[j];
   if(m+S>r.D){paid++;break}
   if(m+S<r.m+r.S)continue;
   if(m>=r.m){total--;free++;if(j<i-1)nonlocal++;break}
   if(m!==r.m-1)throw Error("physical");
   S=r.S;
  }
 }
 return [total,nonlocal];
}
function brute(cells){
 const m=Math.min(...cells.map(([s,d])=>d-s-1));let p=1n,s=cells[0][0],B=[];
 for(const [a,d] of cells){while(s<a){p^=p<<1n;s++}for(let v of [p<<BigInt(d-s-1-m),p<<BigInt(d-s-m)])while(v){let j=v.toString(2).length-1;if(B[j])v^=B[j];else{B[j]=v;break}}}
 return B.filter(Boolean).length;
}
let seed=53931;const rand=n=>{seed=(Math.imul(seed,1664525)+1013904223)>>>0;return (seed>>>16)%n};
const fixture=[[1,7],[1,9],[2,10],[4,12],[5,12]];
if(rank(fixture).join()!=="7,1"||brute(fixture)!==7)throw Error("fixture");
let nonlocal=0;
for(let k=0;k<300000;k++){
 let Q=2+rand(7),E=rand(24),c=rand(24),C=[];
 for(let j=0,N=4+rand(32);j<N;j++){
  let h=rand(4*Q);E+=h;c+=rand(h+1);
  let p=[Math.floor(c/Q),Math.floor(E/Q)];
  if(C.at(-1)?.join()!==p.join())C.push(p);
 }
 let [n,b]=rank(C);if(n!==brute(C))throw Error(JSON.stringify(C));
 nonlocal+=b;
}
console.log({checked:300000,nonlocal});
```
