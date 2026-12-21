# Six vertices already support four private parties

Extend [Euler's three-register gate](euler-chan-pak-three-party-intersection-gate.md) and [ordered Kraft communication law](euler-chan-pak-ordered-communication-kraft-registers.md). Four independent arc bits can be combined into their AND in the Hamilton-path phase mod4 on a strong tournament on **six vertices**. Six is optimal; no strong gate of this type with five private arcs exists even on seven vertices. This is an exact local result, not a missing Chan–Pak value.

## Gate

Use lexicographically ordered pairs (i,j),0≤i<j<6, numbered from0, and mask bits1 for i→j. The exceptional mask is 80, private coordinates [7,8,11,12], i.e. arcs (1,4),(1,5),(2,5),(3,4). A private bit1 retains that coordinate's orientation in mask80; bit0 flips it. For flip subsets listed in little-endian order across those four coordinates the Hamilton path counts are
```
27 37 29 33 29 37 29 29 37 37 37 33 37 37 33 29
```
All sixteen are strong. Only the zero flip subset gives 3 mod4, proving the AND gate. The private undirected graph's four edges form a five-vertex path 3−4−1−5−2, with vertex0 outside. Thus the private information lies on a single degree-two path, even though the host is strong.

## Exact subcube census

For each strong exceptional mask (H=3 mod4), recursively append an arc to the private set iff toggling it from every existing subcube vertex yields a strong tournament of H=1 mod4. This enumerates exactly the AND gates, with the all-1 input as unique exceptional corner. The counts by dimension:
```json
[{"n":5,"counts":[184,1080,1320,0,0,0,0,0,0,0,0],"best":{"dim":2,"m":12,"bits":[1,2],"arcs":[[0,2],[0,3]],"hs":[11,9,9,9]}},{"n":6,"counts":[9120,68160,132480,61920,11520,0,0,0,0,0,0,0,0,0,0,0],"best":{"dim":4,"m":80,"bits":[7,8,11,12],"arcs":[[1,4],[1,5],[2,5],[3,4]],"hs":[27,37,29,33,29,37,29,29,37,37,37,33,37,37,33,29]}}]
```
At n5 max dimension2; n6 max4 and 11,520 labelled four-dimensional subcubes, none of dimension5. At n7 it suffices to choose the first six vertices from all 56 labelled representatives of six-vertex isomorphism classes, and then choose the 64 orientations from the seventh vertex. Every n7 labelled input can be relabelled to such a root. Exhaustive recursive search checks 1284 exceptional roots and 56494 distinct masks encountered in the search. The counts over this deliberately redundant representative bank (not a labelled or isomorphism-class census):
```json
{"n":7,"reps":56,"best":{"dim":4,"m":525346,"bits":[8,11,17,19],"arcs":[[1,4],[2,3],[3,6],[4,6]]},"evaluated":56494,"root":1284,"counts":[1284,13343,35100,14357,377,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0]}
```
The maximum remains4. This proves no strong five-private-arc AND gate at n≤7; smaller n also follow by counting strong labels: at n≤4 for n≤3 there are fewer than 16 strong labelled tournaments. At n4 there are 24 strong labelled tournaments but every strong n4 tournament has H=5, so none has a 3-mod-4 exceptional corner.

## Standalone check for n=6,7

For each mask obtain the directed adjacency array by the prescribed ordering. Strongness is tested by forward and backward reachability from vertex0. Compute number of Hamilton paths with the ordinary subset dynamic program D(S,i): D({i},i)=1, and add D(S,i) to D(S∪{j},j) for each unused j with i→j; sum D(full,i). Mod4 suffices for census and exact integers give the displayed witness. For n7 enumerate representative roots by generating all permutations of each unseen six-vertex mask (then mark its orbit seen), extend each representative by every orientation of its six edges to vertex6, and recursively search:
```js
function subcubes(mask,good,edges){
 let counts=Array(edges+1).fill(0);
 if(good(mask)!==3)return counts;
 function visit(start,bits,subs){
  counts[bits]++;
  for(let i=start;i<edges;i++){
   const b=1<<i;
   if(subs.every(s=>good(mask^s^b)===1))
    visit(i+1,bits+1,subs.concat(subs.map(s=>s^b)));
  }
 }
 visit(0,0,[0]);return counts;
}
// good returns 0 if not strong, or the odd H residue modulo4.
```

## Communication consequence

Concatenate m gates by ordered joins, then apply the strong cyclic wrapper from [Shannon's marked border](shannon-chan-pak-strong-border-one-eighth-communication-wedge.md) to preserve H modulo4 and make the whole host strong. The same one-bit answer is parity of four-way intersection. With independent prefix-free messages to a referee, exactly4m bits are necessary: all other parties can choose isolating vectors. On a one-pass private chain it is exactly3m (fix intermediate inputs all ones, each message must injectively encode the first input; averaging over uniform first input prices all three messages together).

On an ordered public board with only the fourth party needing the bit, Euler's recurrence gives D₃(m)=2m+1 for m≥1, *one above* the unrounded log₂(4^m). With public output, the exact budget is 2m+2: the last-output recurrence begins with D₀(s)=1 for s>0, zero for s=0, and D_{r+1}(s)=ceil(log₂ Σ_t binom(s,t)2^{D_r(t)}). After two prior senders, public cost is 1+ceil(t log₂3) for t>0; therefore at the third stage the sum equals 2 L−1 where L=Σ_t binom(m,t)2^ceil(t log₂3), with 4^m<L<2·4^m. Integer L means 2L−1>2·4^m and <4·4^m, giving 2m+2. At m5, costs are 11,12,15,20 respectively, despite the same final bit.

The path-private structure is the degree-two Moore/1/8 wedge analogy made local; the four positions form a higher-order incidence rather than four marginal comparisons; and the marked K4/Smith discussion distinguishes four private bits from their one-bit result. The fourth interaction here is a genuine AND gate, not a claim that arbitrary Hamiltonian spectra are cubic in the arcs.
