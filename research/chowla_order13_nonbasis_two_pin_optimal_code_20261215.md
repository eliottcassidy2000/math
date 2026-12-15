# Order 13: two-orientation pools attain the Hamming bound

The [two-pin graph model](https://github.com/eliottcassidy2000/absolute-shtuka/blob/871860c45e36c47d4bdac70b1221b17635701608/notes/heraclitus-chowla-orientation-two-pin-xor-exact-fault-budget.md) takes XORs of at most two entries of one chosen clean orientation basis. At order 13 that takes 21 reads to correct one wrong return. If the two entries can instead be taken from **any marked orientation addresses**, exactly **18** reads suffice. Both models start with trusted cube readings, so the remaining binary word is the order-13 Pascal gauge. Ordinary singleton pins in this setting need 28 returns.

Each read below is either one named orientation or the XOR of two, indexed on one period modulo 16:

```text
[[3,11],[10,12],[1,10],[0,15],[5,7],[1,4],[8],[1,9],[0,2],[1],[11,12],[4,13],[5,6],[3],[2],[3,14],[7,9],[2,6]]
```

The list defines a binary [18,13,3] code: substitute g(x)=Σ_(j<13) c_j [j is a bit-subset of x] in each row. Exhaustive evaluation gives 29 nonzero codewords of weight three and none of weight less. This deterministic replay verifies all 8,191 nonzero coefficient vectors independently of the search that found the bank.

```js
const bank=[[3,11],[10,12],[1,10],[0,15],[5,7],[1,4],[8],[1,9],[0,2],[1],[11,12],[4,13],[5,6],[3],[2],[3,14],[7,9],[2,6]];
const ev=(m,x)=>{let v=0;for(let j=0;j<13;j++)if((j&x)===j)v^=(m>>j)&1;return v};
let minimum=18,atThree=0;
for(let m=1;m<8192;m++){
 const w=bank.reduce((s,R)=>s+R.reduce((t,x)=>t^ev(m,x),0),0);
 minimum=Math.min(minimum,w); if(w===3)atThree++;
}
if(minimum!==3||atThree!==29)throw Error([minimum,atThree]);
```

The lower bound is unrestricted for fixed binary reads: 2^13 disjoint radius-one balls in n output bits require 2^13(n+1)≤2^n. At n=17, 18>16, so n≥18. This does not assert an adaptive bound or compare codes with more than one bad return.

The address values 13, 14 and 15 in the bank need not be interpreted as three additional independent data bits. They are available *dependent* orientations and serve as short combinations in the address chart. This is what the fixed-basis graph model disallows. There are four singleton reads and fourteen pair reads, hence 32 tapped orientations before deduplicating. If the raw fault is on a physical orientation and distinct addresses in additional periods are available, assign each tap a separate actual address of its named residue. A single such fault then affects at most one returned read, and the same code applies, costing 32 distinct raw taps for 18 returned reads. We make no claim for fault reuse when the exact same physical address is tapped more than once.

[Sharp individual-pin cost](https://github.com/eliottcassidy2000/math/blob/00e8efbd91079819156e894ef378e29c63cdd9a3/research/chowla_root_orientation_pin_fault_budget_20261215.md) · [marked cube observation](https://github.com/eliottcassidy2000/math/blob/ca5c77136b4c30eceeeb573587fcaf651d7c9801/research/chowla_tournament_two_cube_banks_sharp_span_20261215.md) · [graph fault budgets for separate CRT clocks](https://github.com/eliottcassidy2000/math/blob/9163f39da610c0395f0eec06b5331ac1837f43a4/research/selfridge_fermat_rectangle_parity_row_kernel_20261215.md). The comparison prices returned frames separately from physical taps, not arithmetic cancellation.
