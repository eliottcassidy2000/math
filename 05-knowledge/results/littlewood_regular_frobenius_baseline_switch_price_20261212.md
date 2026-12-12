# Independent antipode switches still have exact price 353

Allow each of the 27 columns to choose independently which of its thirteen vertical antipodes to swap, starting from **any common regular baseline tournament** on the vertical points. Use the horizontal-difference orientation between columns as before. The exact regular minimax over this bigger class remains **353**. Thus obtaining 351 in the cyclic column-local problem would require columns not all obtained from one tournament by swaps inside antipodes. The proof does not impose the paired block geometry or synchronized masks in advance.

## A parity graph hidden in the baseline

The comparison within column x at shift k is the baseline against the result of swapping exactly the antipodes whose binary choices at x and x+k agree. Write a_i(k) for the agreement count of the necklace of pair i. Its mean over k!=0 is at least 13.

All inter-antipode orientations are 2×2 bit tables. In the following table, (d_i,d_j,d_ij) gives the number of disagreements from swapping only i, only j, or both.

| Pattern | Disagreements | Imbalance between the two rows or columns |
| --- | --- | --- |
| Constant | (0,0,0) | zero |
| One exceptional corner | (2,2,2) | odd at both pairs |
| Stripe | (4,0,4) or (0,4,4) | even at both |
| Checkerboard | (4,4,0) | zero |

An antipode has one internal arc, giving odd difference between its two outdegrees. Baseline regularity therefore requires an odd number of compensating odd contributions at that pair. These come only from exceptional corners and split orientations to the single fixed vertical point. Draw an edge in a graph on the thirteen antipodes for every exceptional-corner table. Mark a vertex if its two edges to the fixed point have opposite directions. Taking outdegree differences modulo two shows that graph degree plus the mark is odd at each vertex. In particular the number r of marked vertices is odd. If there are c graph edges, 2c+r>=13, hence c+r>=7.

Each corner table contributes two discrepancies in each column where at least one of its two necklaces agrees with its shift. Its mean over all nonzero shifts (summed over columns) is at least 26. The same lower bound applies at each marked vertex, which contributes 2a_i(k). Thus the mean total cost is at least 13*13+7*26=351, counting the thirteen internal antipodal orientations as well.

## Equality forces the previous synchronized skeleton

If every shift had cost at most 351, every preceding bound would be tight. In particular all necklaces would be balanced and every shift would cost 351. From c+r=7 and 2c+r>=13 with r odd we get r=1, c=6, and every graph degree plus mark equals one. Hence the corner graph is precisely a matching on the twelve unmarked vertices. Tightness forbids any stripe table, since its active necklace has positive mean. Every checkerboard must contribute zero at all shifts.

For a matching edge, its two necklaces must have identical agreement sets at every nonzero shift: otherwise the union in the corner contribution has mean strictly larger than either individual mean. Equivalently the necklaces agree up to complement, since equality of their agreement sets for shift 1 alone makes their pointwise XOR constant. In this situation all remaining nonzero contributions are exactly those of the [synchronized paired class](./littlewood_shared_regular_frobenius_27_minimax_20261212.md):
```
4 * sum of the six matched agreements + 3 * the marked agreement.
```
The exhaustive balanced-mask congruence from that note rules out a constant cost 351 on the cyclic length-27 clock. The global costs are odd, so the lower bound becomes 353. The previous explicit masks realize it here unchanged.

The small table check below is independent of the 20,058,300-mask scan in the earlier note. It enumerates all sixteen 2×2 blocks, reporting swap costs and the two parity bits of the outdegree differences.

```js
let types={};
for(let mask=0;mask<16;mask++){
 const b=(i,j)=>(mask>>(2*i+j))&1;
 const rd=b(0,0)+b(0,1)-b(1,0)-b(1,1),cd=b(0,0)+b(1,0)-b(0,1)-b(1,1);
 const d=[[1,0],[0,1],[1,1]].map(([a,c])=>[0,1,2,3].reduce((s,h)=>s+(b(h>>1,h&1)!==b((h>>1)^a,(h&1)^c)),0));
 const key=[...d,Math.abs(rd)%2,Math.abs(cd)%2].join();
 types[key]=(types[key]??0)+1;
}
console.log(types);
```
