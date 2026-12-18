# Flat sixth-row seams form a two-state interval automaton

The [changing-mask quantization](https://github.com/eliottcassidy2000/math/blob/b8fd670e67fd8a5e2d5d44ef437e8f0142c13d9f/research/hardy-gilbreath-flat-depth-six-seam-changing-masks.md) gives 64 legal masks and integer drift k. Keeping the ordered complement pair rather than only the counts by |k| gives a compact exact description of **entire flat tapes**. Label each pair by its mask m<128, and call its complement the high-bit state.

For each pair there is one integer r. In the low-bit state every integer in [−r,r−1] is allowed, and in the high-bit state every integer in [−r+1,r] is allowed. No integer inside either interval is missing. Even k stays in the same state; odd k changes state. The complete radius table is
```
r=2: 3 63
r=3: 6 12 18 48 72 86 96 106
r=4: 9 23 29 33 53 71 83 89 101 111 123
r=5: 24 36 46 58 66 92 116
r=6: 43 77 113
r=7: 126
```
Each window underlying row six has length seven, shorter than a block, so every window sees at most one seam. Consequently a tape is flat exactly when its sequence follows these two-state transitions. A sufficiently high initial common gap level makes any finite accepted sequence positive; infinite sequences with bounded or nondecreasing heights also admit a fixed positive start.

## Sharp macroscopic speed and a failure of the AP implication

Put E=2 floor(r/2). Even steps have absolute size at most E in either state. Odd steps alternate directions in the state graph; each consecutive pair of *odd steps*, irrespective of the even steps in between, has signed sum between −2E and 2E. In fact the allowed odd intervals in the two states are negatives of one another, and their width is at most 2E. Thus over B seams the signed height change is between −EB−1 and EB+1, and the possible overshoot of 1 comes only from a final unpaired odd step at an odd r. The limiting maximum absolute speed is E, attained by repeating k=±E in one state. So the one-seam height 7 does not give speed 7 on long tapes: the sharp maximum is 6.

Flatness does **not** force even an approximate affine progression of block sums with sparse edits. For m=23 use the same mask in every block and alternate common height levels U and U+2Δ. Both drifts ±2 are legal and every real sixth-row read remains Δ. The eight-gap block sums alternate between two levels separated by 16Δ. A constant comparison sequence agrees with at most ceil(B/2) of B block totals; any nonconstant affine progression can meet each of the two values at most once, hence agrees at at most two indices. More generally any prescribed binary tape of these two heights remains exactly flat. This is an exact real-row countermodel to deriving sparse affine block sums from saturation alone, not a counterexample for actual primes.

## Exact replay

```js
const bits=m=>Array.from({length:8},(_,i)=>(m>>i)&1);
function read(x){while(x.length>1)x=x.slice(1).map((v,i)=>Math.abs(v-x[i]));return x[0]}
const legal=m=>{const x=bits(m);return (x[0]^x[2]^x[4]^x[6])&&(x[1]^x[3]^x[5]^x[7]);};
const allowed=(m,k)=>{
  const x=bits(m).concat(bits(m^(k%2?255:0)).map(v=>v+k));
  return [2,3,4,5,6,7].every(i=>read(x.slice(i,i+7))===1);
};
const radii={2:[3,63],3:[6,12,18,48,72,86,96,106],
4:[9,23,29,33,53,71,83,89,101,111,123],5:[24,36,46,58,66,92,116],
6:[43,77,113],7:[126]};
for(let m=0;m<128;m++)if(legal(m)){
  const r=Number(Object.keys(radii).find(r=>radii[r].includes(m)));
  if(!r)throw Error("missing mask");
  for(let k=-7;k<=7;k++){
    if(allowed(m,k)!==(-r<=k&&k<=r-1))throw Error("low");
    if(allowed(255^m,k)!==(-r+1<=k&&k<=r))throw Error("high");
  }
}
```
