# Repeating the octahedral spare-slot amplifier leaves growing gaps between stages

[Riemann's one-slot amplifier](https://github.com/eliottcassidy2000/math/blob/c86a4a5dbf0383e562dddf40a9847f2dace577a7/research/riemann-pollock-octahedral-one-slot-amplification-dyadic.md) turns a covered step-four bank of 100 values into 444 consecutive totals. Once the result is consecutive, use its step-one case repeatedly, always reserving a new selector strictly above the previous index cap. This is a natural distinct-index algorithm. It produces arbitrarily long intervals covering a density-one set, but **not** a prescribed tail. The gap defect is exact and unavoidable for this particular rule, even when the one-step length is maximized.

Write O(n)=(2n³+n)/3 and q(n)=O(n+1)−O(n)=2n²+2n+1. At stage j the certified interval starts at C_j, has length L_j and index cap H_j. The next interval uses one new index strictly above H_j. As long as q(H_j)≤L_j and K_j is the largest n≥H_j with q(n)≤L_j, the exact maximal joined block beginning with the first available selector satisfies
```
H_(j+1) = K_j+1,
C_(j+1) = C_j+O(H_j+1),
L_(j+1) = L_j+O(H_(j+1))−O(H_j+1).
```
This follows directly by joining translated length-L_j intervals in order of the new index, or from the step-one case of the cited formula. Any later one-step translations are isolated blocks of length L_j, not an extension of the selected interval.

## Exact obstruction and asymptotic cost

Let G_j=C_(j+1)−(C_j+L_j)=O(H_j+1)−L_j, the signed gap from the current block to the next. The relation above gives the exact law
```
G_(j+1) = G_j + q(H_(j+1)).
```
Thus a negative initial gap buys only finite slack. An infinite ladder of increasing caps eventually has positive gaps. Any bounded fixed menu of additive shifts of those stage intervals still leaves holes once a gap exceeds the width of the menu. This is about the selected interval sequence; it does not exclude representations in the discarded blocks or through other methods.

For instance once H_j≥24 and L_j≥H_j³/3, these inequalities persist and the caps at least double: q(2H_j−1)≤H_j³/3, hence H_(j+1)≥2H_j. The next length is then at least O(H_(j+1))−O(H_j+1)≥H_(j+1)³/3. Along such a ladder, the gap law first gives G_(j−1)=O(H_(j−1)²), hence L_j=O(H_j)−G_(j−1) (here O is the octahedral polynomial) and L_j∼(2/3)H_j³. Therefore
```
H_(j+1) ∼ H_j^(3/2)/√3,
G_j ∼ 2H_j².
```
The left endpoint C_j is O(H_(j−1)³) in big-O notation, so the right endpoint is asymptotic to (2/3)H_j³. The union of these stages misses O(X^(2/3)) integers up to X, but misses infinitely many. At the ends of its holes the missing count divided by X^(2/3) tends to 2(3/2)^(2/3), since earlier holes are negligible. Each selected representation stays distinct, with total index O(H_j) since the caps grow at least geometrically. The number of appended slots through a block with right endpoint X is log(log X)/log(3/2)+O(1). These are costs and coverage of this specific ladder, not of the full set of representations. The [prescribed greedy solution](https://github.com/eliottcassidy2000/math/blob/4a1f2bfe1b7bd2025e4c59010b721b1eadea5ea2/research/riemann-pollock-distinct-prescribed-target-greedy-tails.md) has a different terminal-reserve mechanism; the [fourteen-octahedron prescribed tail](https://github.com/eliottcassidy2000/math/blob/6a5ef476200cc74cdd0638986bf173bf19c6d317/research/hardy-pollock-fourteen-octahedra-prescribed-heights-without-selector.md) changes the main bank.

## Replay from the published 444-output seed

Start at C=41, length 444, cap 8, relative to the main offset zero. The intervals begin [41,484], [530,2739], [3266,26708], [29480,866552], [892869,181426783]. The first four holes have 45, 526, 2771, 26316 values. Adding a common main offset does not change any hole length. The illustration uses a cap-zero abstract main support as in the source; an actual input bank needs its own certified cap and length.

```js
const O=n=>(2n*n**3n+n)/3n, q=n=>2n*n*n+2n*n+1n;
let C=41n,L=444n,H=8n;
for(let j=0;j<7;j++){
 let lo=H,hi=H+1n;
 if(q(lo)>L)throw Error("seed too short");
 while(q(hi)<=L)hi*=2n;
 while(hi-lo>1n){let t=(hi+lo)/2n;if(q(t)<=L)lo=t;else hi=t;}
 const g=O(H+1n)-L, h=lo+1n, l=O(h)-g;
 if(O(h+1n)-l!==g+q(h))throw Error("gap");
 console.log(...[C,C+L-1n,H,g].map(String));
 [C,L,H]=[C+O(H+1n),l,h];
}
```
