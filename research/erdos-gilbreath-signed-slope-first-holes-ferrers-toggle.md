# Signed staircases have missing slopes just below the Pascal maximum

[Euclid's one-variable phase theorem](https://github.com/eliottcassidy2000/math/blob/44f6705817bd82f94fccc0190fd30e195aed0828/research/euclid-gilbreath-single-variable-exact-phase-modulus.md) reduces the exact universal modulus to the lcm of attainable nonzero slopes and realizes every strict sign stencil by rebuilding positive rows. A single variable at distance A and B steps from the two sides has N=binom(A+B,A) signed paths. Parity and the bound N are necessary, but they are **not sufficient**.

If A,B≥4, the only magnitudes N−2k with 0≤k<min(A,B) are the ones with k=0,1,2. Moreover k=min(A,B) is attainable. Thus a central depth-eight site has maximum 70, attains 70,68,66 and 62, but cannot attain 64. This obstruction is about overlapping paths, not real-prime admissibility.

## A path is the boundary of a Ferrers ideal

View the influence cone as the oriented A-by-B rectangle of monotone paths. After changing the sign by column parity, an ordinary subtraction edge can be treated as an addition edge with the comparison sign at the receiving vertex. Compare two paths that differ by swapping the two steps across one square. The ratio of path weights is the product of the two intermediate vertex signs, denoted ε_f for the corresponding face f. On each antidiagonal those constraints use consecutive vertices in a chain, so every choice of ε_f is attainable by vertex signs. Paths correspond to order ideals I in the rectangle: starting from the empty ideal, successive square swaps multiply the weight by ε_f. Thus the signed slope, up to global sign, is

    Σ_(I order ideal) ∏_(f in I) ε_f.

This complements the [Ferrers overlap test](https://github.com/eliottcassidy2000/abstract-structures/blob/ccdcd7e1aeceb3209b817f240571061695c69bd8/abstract-concepts/gilbreath-minimum-pairwise-cone-overlap.md): independent labels on faces do not make individual path signs independent.

## Toggling a face forces a minimum number of dissenting paths

An active face (ε_f=−1) gives a disjoint pairing between ideals where f may be added and their counterparts where f may be removed. In every pair the path signs are opposite. For face (i,j), the number of flippable pairs is

    binom((i−1)+(B−j), i−1) · binom((A−i)+(j−1), A−i).

Indeed the ideals in a toggle must contain all strict predecessors and no strict successors. The remaining incomparable sites split into the two rectangles above, with no relation between them. If 1<i<A the factors are at least B−j+1 and j, whose product is at least B. If i is a boundary and the face is neither minimum nor maximum, the nontrivial factor is at least A. Therefore any active face except the minimum and maximum forces at least min(A,B) minority paths.

Below this threshold only the two extreme faces may be active. The minimum occurs in every ideal except the empty one; the maximum occurs only in the full ideal. Up to a global sign their flips can affect just those two extreme paths, independently. This proves exactly the claimed possibilities below threshold. To attain the threshold itself, activate the minimum and a face immediately next to it. For face (2,1), precisely B+1 ideals omit the face; they form the chain in the first row. After the minimum flip, exactly B paths (the nonempty ideals in that chain) have the opposite sign. Face (1,2) gives A instead, so choose the smaller.

## Exact finite spectrum and modulus

Tracking the derivative of just the editable input forward avoids storing full stencils. At each cell both signs of the difference of the parent derivatives are allowed, and Euclid's reverse realization shows no formal state is spurious. Depth 8 is the first failure of the parity-and-size prediction. The new exact moduli, in units of the input step, are:

| Depth | Modulus |
|---:|---:|
| 7 | 4512611027925 |
| 8 | 144403552893600 |
| 9 | 1182266884102822267511361600 |
| 10 | 105147685755885130546486214208190838917628918803536000 |

Replay: for source indices up through the middle (the rest reflect), the only omitted parity-compatible magnitudes up to depth 10 are (depth, source, magnitude)=(8,4,64), (9,4,120), (10,4,204), (10,5,244), (10,5,246).

```js
function slopes(t,j){
 let S=[Array.from({length:t+1},(_,i)=>+(i===j))];
 for(let r=0;r<t;r++){
  const M=new Map();
  for(const v of S){const a=[];function f(i){if(i===v.length-1){const b=a.map(x=>x===0?0:x);M.set(b.join(","),b);return;}
   const d=v[i+1]-v[i];a[i]=d;f(i+1);if(d){a[i]=-d;f(i+1);}}
   f(0);
  }
  S=[...M.values()];
 }
 return [...new Set(S.map(v=>Math.abs(v[0])))].sort((a,b)=>a-b);
}
function gcd(a,b){return b?gcd(b,a%b):a;}

const holes=[],mods=[];
for(let t=1;t<=10;t++){
 const S=Array.from({length:Math.floor(t/2)+1},(_,j)=>slopes(t,j));
 for(let j=0;j<S.length;j++){
  const B=S[j].at(-1);
  for(let v=B&1;v<=B;v+=2)if(!S[j].includes(v))holes.push([t,j,v]);
 }
 mods.push(String(S.flat().filter(Boolean).reduce((l,x)=>{let y=BigInt(x);return l/gcd(l,y)*y},1n)));
}
if(JSON.stringify(holes)!=="[[8,4,64],[9,4,120],[10,4,204],[10,5,244],[10,5,246]]")throw Error(holes);
console.log(mods);
```

For actual consecutive primes this is a universal upper-budget calculation and a way to rule out proposed slopes; it does not decide which strict sign chambers occur or prove the prime-2 wall.
