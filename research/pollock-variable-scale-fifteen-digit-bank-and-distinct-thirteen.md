# Reuse all the digits: fifteen per seven slots, thirteen per eight distinct slots

The [seven-slot octal digit](https://github.com/eliottcassidy2000/math/blob/379276eccafb59497a3143aaf0287292c7242655/research/pollock-fixed-moment-seven-slot-octal-bank.md) uses doubling to make the slot gap exactly eight times larger. There is no need to require a perfect-cube radix. Overlap intervals instead.

## Two exact block certificates

For F(x)=(x³−x)/6, the following fifteen rows all have sum **91**, squared sum **1629**, and consecutive F-totals **5668 through 5682**. They occupy seven slots (repetitions allowed).
```
[3,7,8,8,17,23,25]
[1,6,10,14,16,16,28]
[1,8,9,12,13,21,27]
[4,5,6,14,14,22,26]
[4,4,7,13,17,19,27]
[2,6,10,12,12,24,25]
[1,9,10,11,11,23,26]
[2,4,12,13,16,16,28]
[1,9,9,10,14,21,27]
[2,4,12,14,14,17,28]
[5,6,7,7,19,22,25]
[4,6,6,10,18,21,26]
[5,5,5,13,15,22,26]
[4,4,9,10,16,22,26]
[2,7,9,9,18,19,27]
```
For an everywhere-distinct construction, the following thirteen eight-slot rows all have sum **124**, squared sum **2730**, and consecutive F-totals **11317 through 11329**. In each row the eight indices are pairwise distinct.
```
[1,4,7,17,19,21,22,33]
[3,4,6,12,18,24,28,29]
[1,3,11,14,15,23,25,32]
[2,4,7,13,18,22,28,30]
[1,3,9,16,18,21,23,33]
[2,4,6,16,17,23,24,32]
[1,5,7,15,16,22,27,31]
[1,6,8,10,18,24,27,30]
[1,3,11,13,17,21,26,32]
[1,4,10,12,16,24,26,31]
[2,3,9,12,19,21,27,31]
[2,5,6,12,20,22,26,31]
[1,2,13,15,16,19,25,33]
```
The replay verifies these witnesses directly. No global optimality for either small block is asserted.

## Variable scales give radix d from any d-digit block

Suppose a fixed-moment block realizes d consecutive values in k slots. After building an interval of length L, dilate the next block by a=floor(L^(1/3)). Dilation multiplies its differences by a³, since the lower moments agree; a common translation of that block leaves the differences unchanged, since all extra linear and quadratic terms agree. The new interval is a union of d intervals of length L at gap a³ between their starts. Since a³≤L, their union is consecutive and has length
```
L_new = L+(d−1) floor(L^(1/3))³.
```
Start at L=1 (no blocks). The recurrence gives L_j asymptotic to a positive constant times d^j: a³/L=1−O(L^(−1/3)), while a³≥L/8 gives geometric growth and hence a convergent sum of relative losses. The total index sum is O(L_j^(1/3)) and squared sum O(L_j^(2/3)) by geometric growth of scales. In each constructed interval both moments stay fixed. Thus the fifteen-choice block gives **7 log₁₅ M+O(1)** slots for M consecutive values, reducing the asymptotic slot cost from the octal bank's **7 log₈ M**.

For distinct indices, use the thirteen-choice block and translate each scaled block just beyond the greatest possible index of all earlier blocks. These shifts guarantee distinctness across as well as within blocks. The sum of the shifts is still O(L_j^(1/3)): a scale from u rungs back receives at most u+1 copies, and geometric decay makes the weighted sum finite. The analogous square bound holds because cumulative shift is O of the current scale. This gives **8 log₁₃ M+O(1)** pairwise distinct positive slots at cube-root total-index cost. Both expansions give actual consecutive F-values, and transfer to the four other Platonic families by their fixed-moment affine factors. They do not give fixed-budget Pollock coverage.

The [six-slot obstruction](https://github.com/eliottcassidy2000/math/blob/853c2e16af08ea18fada1beda302bab9ec4eabcc/research/pollock-fixed-moment-fiber-slot-and-parity-obstruction.md) still applies to one whole interval inside one fixed five-slot fiber. The variable-spacing proof is an exact gap-overlap construction rather than storage of independent powers of two. It uses the same distinction as the [Gilbreath physical-word gluing](https://github.com/eliottcassidy2000/math/blob/8a5014cf29a58fe758923ffaa06010b5b5430fdb/research/gilbreath-hub-near-capacity-physical-word-gluing.md): preserve each physical witness as the range of compatible starts expands.

```js
const R=[[[3,7,8,8,17,23,25],[1,6,10,14,16,16,28],[1,8,9,12,13,21,27],[4,5,6,14,14,22,26],[4,4,7,13,17,19,27],[2,6,10,12,12,24,25],[1,9,10,11,11,23,26],[2,4,12,13,16,16,28],[1,9,9,10,14,21,27],[2,4,12,14,14,17,28],[5,6,7,7,19,22,25],[4,6,6,10,18,21,26],[5,5,5,13,15,22,26],[4,4,9,10,16,22,26],[2,7,9,9,18,19,27]],[[1,4,7,17,19,21,22,33],[3,4,6,12,18,24,28,29],[1,3,11,14,15,23,25,32],[2,4,7,13,18,22,28,30],[1,3,9,16,18,21,23,33],[2,4,6,16,17,23,24,32],[1,5,7,15,16,22,27,31],[1,6,8,10,18,24,27,30],[1,3,11,13,17,21,26,32],[1,4,10,12,16,24,26,31],[2,3,9,12,19,21,27,31],[2,5,6,12,20,22,26,31],[1,2,13,15,16,19,25,33]]];
const specs=[[91,1629,5668],[124,2730,11317]];
for(let t=0;t<2;t++)for(let j=0;j<R[t].length;j++){
 const x=R[t][j], [S,Q,J]=specs[t];
 if(x.some(a=>a<1)||(t===1&&new Set(x).size!==8)||
 x.reduce((s,a)=>s+a,0)!==S||x.reduce((s,a)=>s+a*a,0)!==Q||
 x.reduce((s,a)=>s+(a*a*a-a)/6,0)!==J+j)throw Error([t,j]);
}
```
