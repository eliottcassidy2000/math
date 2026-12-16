# Exactly d+2 labels rule out mixed deletion-proof Gilbreath orientations

For every depth d≥3, the exact cutoff is **d+2 labels**. If every ordered d+1-subset of a catalogue is required to have the same strict increasing/decreasing direction in each pre-apex difference row, that direction word is constant as soon as the catalogue has d+2 labels. A mixed word is possible on d+1 labels for every d≥3. This improves the [additive logarithmic cutoff](https://github.com/eliottcassidy2000/math/blob/356c8fea6bdc515f46c2b751e96ed42b8e862472/research/gilbreath-mixed-orientation-deletion-barrier-additive-log.md). It is a deletion-proof catalogue result, not a restriction on actual consecutive primes.

## Delete just the last point in the first changing comparison

Write Δ for signed forward difference. Because the directions of the absolute-difference rows are prescribed strictly, each absolute row is its signed row multiplied by a fixed sign (the product of the earlier comparison signs). If the first direction is downward, reverse and negate the catalogue; this reverses the comparison directions and keeps the catalogue in increasing order. Thus, if there is a first change at signed order r with 3≤r≤d, then Δ^j is strictly positive for 1≤j<r and Δ^r is strictly negative whenever the corresponding selected entries are consecutive in an allowed subset.

Use only the first d+2 labels x₀,...,x_(d+1), and write g_i=x_(i+1)−x_i. In the first full consecutive subset set A=Δ^(r−1)x₀ and B=Δ^(r−1)x₁. Both are positive, so Δ^r x₀=B−A>−A.

Now compare A to the *last gap covered by that lower-order difference*. Forward Newton expansion on the gap row gives
```
g_(r−2) = sum from j=0 to r−2 of binom(r−2,j) Δ^(j+1)x₀  ≥ A.
```
Every term is positive, and the final term is exactly A. The gaps strictly increase because order two is positive; in particular g_r>g_(r−2). Both comparisons needed for that last inequality are visible in the consecutive subset x₁,...,x_(d+1), since r≥3.

Take the d+1-subset omitting x_r. Its first order-r comparison uses x₀,...,x_(r−1),x_(r+1). Replacing only the last coordinate of a forward difference adds exactly x_(r+1)−x_r=g_r. The new order-r value is B−A+g_r>0. That contradicts the required negative direction. No growth estimate on the diameter is involved.

## Sharp example on d+1 labels

Use x_i=2^(i+1) for 0≤i<d and x_d=2^(d+1)−3. The pure geometric tape has Δ^j x_i=2^(i+1). Windows not ending at the last point are unchanged. Those ending at that point lose exactly 3, since the last coefficient is +1. Every order j<d stays positive (the window then starts at i≥1), but the order-d entry is 2−3=−1. Therefore the comparison word is up until its final, downward comparison. For d=3 this gives (2,4,8,13), a second example beside (0,1,4,8). All labels can be scaled by any prescribed positive wheel multiplier without changing the proof, though that does not supply any control over which labels a prime sieve selects.

```js
for(let d=3;d<=80;d++){
 let row=Array.from({length:d+1},(_,i)=>(2n<<BigInt(i))-(i===d?3n:0n));
 for(let j=1;j<=d;j++){
  row=row.slice(1).map((v,i)=>v-row[i]);
  if(!row.every(x=>j===d?x===-1n:x>0n))throw Error("sharp example");
 }
}
```
