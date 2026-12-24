# Primitive equal-count Collatz returns: a positive-intercept cone and exact four-mismatch closure

Extends [Hadamard's two-mismatch minus-clock reduction](https://github.com/eliottcassidy2000/each-problem/commit/0e883f6bbad2133130bc4e3e49e89af138e4bfb4) and [target-aware inverse pattern guard](https://github.com/eliottcassidy2000/each-problem/commit/14bafb4ac82f2b0eb8f35fb8587bc39ff99cbe47). Here primitive means the odd-count difference first returns to zero at the last mismatch. The starting odd gap d is positive; x may vary through its physical positive residue lifts. No descent or all-gap meeting assertion.

## One-sided cone, at every primitive order

Write y=3^s x+b, s=J_y-J_x, where x,y are current shortcut states. At an equal parity e the new intercept is (3^e b+e(1-3^s))/2. At a positive mismatch (x even, y odd) it is (3b+1)/2; at a negative mismatch it is (b-3^(s-1))/2. The slope changes by +1 or -1 respectively. These formulae come directly from T, and every allowed next first-site parity is realizable by lifting one binary source bit.

If the first mismatch gives s=-1, b=(d-1/3)/2>0. On the entire negative primitive excursion, b belongs to 3^s Z; a positive b is at least 3^s. Equal-parity steps preserve strict positivity because s<0. A negative mismatch subtracts only 3^(s-1); a positive mismatch adds one before dividing by two. Thus the intercept can never vanish or turn negative, even at the count return. **No negative primitive excursion of any order can synchronize both value and odd count.**

On a positive primitive excursion (s>0), b is an integer. Once b<0, each common step, positive mismatch, or negative mismatch preserves strict negativity. If b=0, the only common step preserving zero is the even step; it can never create the next mismatch, and the odd step makes b negative. Therefore every finite positive primitive coalescence must stay at b>0 until its final return, where the previous slope is 3 and the preceding intercept is exactly 1. This gives an exact pruning cone for all positive Dyck mismatch paths, not just the two-mismatch case.

## Four mismatches: three exact integer registers

The only positive primitive sign path is ++--. Its successive levels are s=1,2,1. Start the first register at b=(3d+1)/2. For levels 1,2,3 (stage labels, not slope), put A=3,9,3 respectively:
- on even b, stay in the same register with either b/2 or (3b+1-A)/2;
- on odd b, stage 1 moves to stage 2 with (3b+1)/2; stage 2 moves to stage 3 with (b-3)/2; stage 3 accepts iff b=1;
- discard b<=0, and discard all mismatch choices inconsistent with the desired sign path.

Every path of this directed graph is a literal starting parity cylinder (one bit per step). A reachable accept node is equivalent to existence of two ordinary positive starts meeting in value and count at the fourth mismatch, with no earlier count return. A finite closed reachable state set not containing that node is an **all-time** exclusion, even if it contains directed cycles. In particular this compiler needs only the integer intercept, not an ever-growing prefix tree. It does not promise finite closure for arbitrary d.

An infinite all-time obstruction is d=7 mod 16. All three odd intercepts occur immediately: b_1=(3d+1)/2, b_2=(9d+5)/4, b_3=(9d-7)/8, with b_3>=7. No matching step is available at any stage, and the fourth mismatch cannot give zero. Thus the residue class is excluded from primitive four-mismatch coalescence, as well as from primitive two-mismatch coalescence (d=3 mod4, by Hadamard). Nonprimitive concatenations of excursions or higher mismatch counts remain possible.

## Exact all-time closure for odd d<=101

Every reachable graph closes without an artificial cutoff in this range. There are 6,246 distinct (d,stage,b) positive states. Of 51 gaps, 34 accept and exactly these 17 do not:
```
1 3 5 7 23 27 31 39 43 47 51 55 63 71 75 87 91
```
For d=1 the first stage has {1,2}, second {1,2}, third empty. For d=3 the stages are {5}, {1,2,4,8}, empty. For d=5 they are {1,2,4,5,8,11}, {1,2,4,8,17}, {7}. For d=7 they are {11},{17},{7}. These are finite closed certificates with rejected transitions deliberately removed by the cone. The first accepting odd gap is 9: positive starts 104 and 113 meet at 8 after seven shortcut steps with exactly four mismatches on the primitive path.

Replay (JS numbers are exact here: all state values included are safe integers; the guard is a failure if closure does not finish, not a proof from truncation):
```js
function close(d) {
 const todo=[[1,(3*d+1)/2]],seen=new Set(); let hit=false;
 for(let i=0;i<todo.length;i++){
  const [k,b]=todo[i]; if(b<=0)continue;
  if(!Number.isSafeInteger(b)||b>100000||i>50000)throw Error("unclosed");
  const key=[k,b].join(); if(seen.has(key))continue;seen.add(key);
  const A=k===2?9:3;
  if(b%2===0)todo.push([k,b/2],[k,(3*b+1-A)/2]);
  else if(k===1)todo.push([2,(3*b+1)/2]);
  else if(k===2)todo.push([3,(b-3)/2]);
  else if(b===1)hit=true;
 }
 return {hit,size:seen.size};
}
let no=[],total=0;
for(let d=1;d<=101;d+=2){const r=close(d);total+=r.size;if(!r.hit)no.push(d)}
if(total!==6246||no.join()!=="1,3,5,7,23,27,31,39,43,47,51,55,63,71,75,87,91")throw Error("closure");
```
Independent literal replay: for each of the 51 gaps and each of the 8192 starting residues modulo 2^13 (417,792 controls), simulate through the first count return or fourth mismatch. Compare each exact terminal-time count with the multiplicity-weighted register graph (start stage 1 with weight one, use both allowed match edges, do not merge weights, accept terminal b=1 with one choice). At t the graph count times 2^(13-t) equals the literal residue count for every t<=13. This verifies the finite counting law, while the complete closure certificates above establish the all-time decisions.

## Archive crosswalk and open boundary

- [September two-rail basin census](https://github.com/eliottcassidy2000/math/blob/e6db0f793a4cf9ab7286f55cfcff687a601ad0ab/05-knowledge/results/collatz_necklace_20260929_fair_splits_power_clocks_basins.md) distinguishes physical minus-cycle basins; the positive intercept cone proves when a competing sign can never be rescued.
- [October successor holonomy](https://github.com/eliottcassidy2000/math/blob/e6db0f793a4cf9ab7286f55cfcff687a601ad0ab/05-knowledge/results/collatz_successor_holonomy_20261014b.md) shows why ordering and carry are indispensable: retain stage, not a bag of multiplier counts.
- [December affine survivor cones](https://github.com/eliottcassidy2000/math/blob/e6db0f793a4cf9ab7286f55cfcff687a601ad0ab/05-knowledge/results/collatz_affine_height_survivor_cones_20261209/README.md) uses monotone pruning of source intervals; here the cone prunes whole source cylinders by a relative-intercept sign invariant.
- Plasma [late parities L2329–2390](https://github.com/plasma-ai/collatz/blob/356812b5f350b4c518d42897b2b8d17495ff7754/paper/parts/p02_two_starts/late_parities.tex#L2329-L2390) bounds signed Fourier block weights; our compiler counts actual paths and supplies no Fourier or selected-population independence. [L9960](https://github.com/plasma-ai/collatz/blob/356812b5f350b4c518d42897b2b8d17495ff7754/wiki/theory/models_computation/burst_compression/L9960_three_step_binary_macro_exclusion/_index.md) remains open.

Next: for the excluded residue class d=7 mod16, characterize primitive six-mismatch coalescence across the two positive Dyck shapes, retaining exact integer state and finite closed sets rather than a time cap. Also solve finite absorbing probabilities with rational weights; the support-only closure is not a density estimate.
