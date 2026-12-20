# Every extra prime kills the recurring wheel, with a sharp span law for large primes

The [prime-11 seam calculation](https://github.com/eliottcassidy2000/math/blob/4813af6053d1e300f4bc05b2412471d3cd17de6b/research/shannon-gilbreath-cap-nine-prime-eleven-mandatory-seams.md) gives mandatory sites in each recurrent component of the 105-wheel at half-gap cap nine and depth-three positive divisibility by three. Those seams do more than kill two laps at 11: they give an asymptotically sharp displacement bound for *every* large extra sieve prime, with no product graph.

In the lifted half-gap coordinate, let C be one recurrent component, S its mandatory residue set modulo 105, and p a prime coprime to 105. For a run confined to C with no vertex divisible by p, write L_p(C) for the maximum displacement between its first and last wheel states. Set g_p(C) to the largest circular gap modulo 105 between the residues of p^(−1)S. Then
```
L_p(C) < p g_p(C)                         (all p coprime to 105),
L_p(C) ≥ p g_p(C)−237                     (p ≥ 1400).
```
The fixed error here is deliberately unoptimized. Hence along each coprime residue class of p modulo 105, the exact leading displacement constant for a confined run is the largest gap of the permuted seam set. This is an optimal large-p statement for the two-wheel admissible model, not a statement about actual primes or about the number of cells in the prime-11 extremizer.

## Why the residue gap is sharp

An internal edge advances by a positive gap at most 9. If no internal edge strictly jumps over a residue s modulo 105, every lifted path that traverses an integer of that residue must land there. At a multiple jp of p this is forbidden. The forced stops are exactly the multiples jp whose indices j belong to p^(−1)S modulo 105. No confined path crosses one, giving the upper bound. Every recurrent component has at least one forced seam, so an infinite lifted walk cannot survive any fixed extra p, not just 11. The finite coarse walk can switch components only finitely often, so this also proves extinction before imposing confinement.

For the lower bound, fix any largest interval between two forced stops. Every strictly interior multiple jp lies at a nonmandatory residue and can be crossed by at least one internal edge of C. If a residue is not occupied by a vertex, some edge must cross it, by following any infinite coarse walk. Translate a chosen crossing edge to each interior forbidden point. All these crossings can be joined without hitting forbidden points in between: choose an anchor vertex on a closed walk of displacement 105, which exists in each of the four components by the replay below. Between any two prescribed vertices use a simple route to the anchor and a simple route away, at cost at most 18(|C|−1)≤1080. Insert as many whole anchor laps as needed to realize any prescribed displacement at least 1080 with the correct phase modulo 105. Between successive crossing edges there are no forbidden sites, and the distances exceed 1080 when p≥1400. Start at the first anchor position at least 28 after the left forced stop (so the three stored gaps cannot touch that stop), and end at the last anchor strictly before the right forced stop. These choices lose at most 132+105=237 units and leave enough room to join the first and last crossing edges, or to connect the two anchors directly in an interval without an interior crossing. This constructs the lower bound.

## Exact census of the leading constants

The four components, of sizes 61,61,29,29, have mandatory residues
```
1,4,13,22,31,34,43,52,88,97
8,17,53,62,71,74,83,92,101,104
4,11,19,23,31,38,46,52,68,74,82,89,97,101
4,8,16,23,31,37,53,59,67,74,82,86,94,101
```
The largest gap over the four components ranges from 15 to 57 as p varies over the 48 units modulo 105. Respectively p≡23 and p≡16 attain the ends; the other classes attaining 57 are 19,86,89. The 11 class has leading constant 18 for large primes in that class; **this does not estimate the exact p=11 maximum**. Reversal pairs have the same largest circular gaps. The result confines the longest-span comparison to a single component; indeed one 29-state component can reach the other through the coarse graph, so a global leading constant needs separate entry/exit analysis.

## Replay notes

Build states and internal edges with the [105-wheel SCC replay](https://github.com/eliottcassidy2000/math/blob/4813af6053d1e300f4bc05b2412471d3cd17de6b/research/shannon-gilbreath-cap-nine-prime-eleven-mandatory-seams.md). In the four SCCs, enumerate directed simple cycles by starting at the least state on the cycle and extending through unused larger states; record the total edge displacement on return. The counts at displacements 105 and 210 are (13,12), (13,12), (2,0), (2,0), respectively. Thus each admits an anchor. For the leading constants, this stand-alone replay checks the arithmetic across all classes:
```js
const seams=[[1,4,13,22,31,34,43,52,88,97],[8,17,53,62,71,74,83,92,101,104],[4,11,19,23,31,38,46,52,68,74,82,89,97,101],[4,8,16,23,31,37,53,59,67,74,82,86,94,101]];
const table={};
for(let p=1;p<105;p++){
  let inv=1;while(inv<105 && p*inv%105!==1)inv++;
  if(inv===105)continue;
  table[p]=Math.max(...seams.map(S=>{
    const a=S.map(x=>inv*x%105).sort((x,y)=>x-y);
    return Math.max(...a.map((x,i)=>(a[i+1]??a[0]+105)-x));
  }));
}
if(Math.min(...Object.values(table))!==15 ||
   Math.max(...Object.values(table))!==57 ||
   table[11]!==18 || table[23]!==15 || table[16]!==57 ||
   Object.keys(table).length!==48)throw Error("class profile");
console.log(table);
```

The independently enumerated finite cycles supply witnesses for the joining argument, not actual consecutive-prime runs. A forced displacement bound is distinct from an admissible word-length bound or a global prime-gap prediction.
