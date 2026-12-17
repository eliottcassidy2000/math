# One global carry charge in the prime-2 corner ribbon

The [diagonal-address test](https://github.com/eliottcassidy2000/math/blob/6f8be6061dc0c46f63b4c2fd7e1a5da20779c12f/research/gilbreath-prime2-diagonal-depth-origin-rank-sharing.md) prices a prospective route by its visited high cells (s,d). [Dyadic lookback](https://github.com/eliottcassidy2000/math/blob/a2c803bfa515d8db9cbc4a9745a0e4e01403cae8/research/gilbreath-prime2-dyadic-carry-jump-lookback-rank.md) refunds some repeated two-band jumps. A shared polynomial envelope gives a more global refund: **in any stretch with no skipped depth bands, all such carry excursions combined cost at most one extra uncropped dimension**, regardless of the number of jumps.

## A two-place degree envelope

Use the corner variables of the diagonal-address test: Q=16384, E is the shifted corner age, c is the physical origin, and d=floor(E/Q), s=floor(c/Q). On a chronological sublist (not necessarily adjacent turns), both raw coordinates are nondecreasing and 0≤Δc≤ΔE. In particular c−E is nonincreasing. Relative to any first cell (s₀,d₀) of such a sublist,

    s−d ≤ s₀−d₀+1.

Indeed s−d belongs to the floor or ceiling of (c−E)/Q. Define δ=1 if s−d ever exceeds s₀−d₀ in this sublist, and δ=0 otherwise. Let D be its last depth band. Its span in each of the three cropped views has dimension at most

    D−d₀+2+δ.                                               (1)

For the proof, write the uncropped generators in the Laurent variable x as x^j(1+x^−1)^s for j=d,d−1. This represents the row with coordinates binom(s,j−t) mod 2, including negative s by expansion at infinity. In rational form every row is x^(j−s)(1+x)^s. Put m=d₀−s₀−1−δ. Remove the common factor x^m(1+x)^s₀. What remains for each row is a polynomial, since j−s≥m and s≥s₀, and has degree at most D−m−s₀. Multiplication back by a common nonzero factor is injective before cropping. Coordinates can be deleted afterwards, not before this common-factor argument. This is a bound using simultaneous common orders at x=0 and x=1, not a claim about descent between arithmetic places.

## Exact uncropped law on contiguous depth bands

If every depth between d₀ and D is visited, (1) is exact. Take the first bottom row, and the top row of the first cell at each depth. Their distinct polynomial degrees give D−d₀+2 directions. If δ=1, also take the bottom of the first cell that exceeds the initial s−d. After dividing by the common factor its constant coefficient is 1. Every row used earlier has zero constant coefficient. If the top of its own depth is taken at that same cell, that top still has zero constant coefficient. Subsequent top rows cannot span this extra row: they have strictly greater degrees, all distinct, so their coefficients must first vanish in any supposed relation. Thus the first excursion adds exactly one, with no further room for another. This argument does not assert equality on the physically cropped banks.

A partition into R consecutive stretches of contiguous depth bands gives an upper bound of D_occ+R+Σδ_i, where D_occ is the number of distinct occupied depth bands and stretches are cut at skipped bands (or use (1) directly on a larger stretch spanning small holes). More generally take any partition into consecutive nonempty cell sublists and sum (1) on its parts. One can minimize by ordinary prefix dynamic programming: append a part starting at any earlier cut, computing its first depth and running maximum of s−d. The proof is just subadditivity of dimension over the parts. The same sum must be at least **3,933** for a possible route in the cited anchored, capped three-view calculation, because each view is bounded by the sum and their required total rank is 11,797. A contiguous route with no excursion therefore needs at least 3,932 distinct depths, and one with an excursion needs at least 3,931. This prices occupied *depths*, not occupied address pairs.

## A physically interpolable separation

Take E_d=dQ+1_{d≡2 mod 3} and c_d=E_d+Q−1 for d=0,…,3929. Then s=d+1_{d≡2 mod 3}, and the raw increments interpolate using (ΔE,Δc)=(1,1). There are 1,310 adjacent-depth jumps of two origin bands and none qualify for the three-cell refund: every such jump is immediately preceded by a diagonal increase of the origin. The local bound is 5,241, enough to pass the minimum 3,933. The new uncropped rank is exactly 3,932, so the three-view rank certificate rules out this corner pattern regardless of low marks. This is a permitted address geometry, not a constructed prime orbit. Proving that all potential first-failure routes have low enough rank is still open.

The related [wrapped Boolean jet cut](https://github.com/eliottcassidy2000/math/blob/e3d287720b0a5f6e3e4c65e8abd4e74824b982d6/research/gilbreath-prime2-hall-dyadic-jet-cut.md) works on the other factor of the tensor. There the mark is a shared high label on two pieces of a low mask. Here it is a common pair of polynomial orders across the high factors. Both have to be evaluated on the actual joint register before counting rank.

## Replay

Tests exact binary rank on 2,048 contiguous raw walks and five repetitions of the separation pattern, including the full 3,930-depth fixture.

```js
console.log((()=>{
const Q=16384;
const make=N=>Array.from({length:N},(_,d)=>d*Q+Number(d%3===2)).map(E=>[E,E+Q-1]);
function bound(raw){
 let d0=Math.floor(raw[0][0]/Q),s0=Math.floor(raw[0][1]/Q),min=d0-s0-1;
 let cells=[];
 for(const [E,c] of raw){const s=Math.floor(c/Q),d=Math.floor(E/Q);if(cells.at(-1)?.join()!==[s,d].join())cells.push([s,d]);min=Math.min(min,d-s-1)}
 let N=cells.length,J=0,C=0;
 for(let i=1;i<N;i++){
  const [s,d]=cells[i-1],[t,e]=cells[i];
  if(t-s>1||e-d>1)J++;
  if(t-s===2&&e-d===1&&i>=2&&cells[i-2].join()===[s,d-1].join())C++;
 }
 return [cells, cells.at(-1)[1]-min-s0+1, N+1+J-C];
}
function exact(cells){
 const s0=cells[0][0],m=Math.min(...cells.map(([s,d])=>d-s-1));
 let p=1n,s=s0,B=[];
 for(const [a,d] of cells){
  while(s<a){p^=p<<1n;s++}
  for(let v of [p<<BigInt(d-s-1-m),p<<BigInt(d-s-m)])while(v){
   const j=v.toString(2).length-1;
   if(B[j])v^=B[j];else{B[j]=v;break}
  }
 }
 return B.filter(Boolean).length;
}
let results=[];
for(const n of [3,6,33,303,3930]){
 const [cells,newBound,oldBound]=bound(make(n)),rank=exact(cells);
 if(rank!==newBound||rank!==n+2)throw Error("repeat fixture");
 results.push([n,oldBound,rank]);
}
let checked=0;
let seed=31415;
const rng=n=>{seed=(Math.imul(seed,1664525)+1013904223)>>>0;return (seed>>>16)%n};
for(let k=0;k<2048;k++){
 let E=rng(12),c=rng(36),raw=[[E,c]],q=4;
 for(let i=0;i<36;i++){E++;c+=rng(2);raw.push([E,c]);}
 const cells=raw.map(([E,c])=>[Math.floor(c/q),Math.floor(E/q)]);
 const s0=cells[0][0],d0=cells[0][1],D=cells.at(-1)[1];
 const delta=Number(cells.some(([s,d])=>s-d>s0-d0));
 if(exact(cells)!==D-d0+2+delta)throw Error("contiguous");
 checked++;
}
return {results,checked};
})())
```
