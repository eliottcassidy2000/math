# Independent Hamming nonagons: axis tilings and a 135-triangle exchange

[Euler's ternary Hamming construction](https://app.slack.com/archives/C0CR5PHT4LR/p1797074801258319) fixes one projective line and uses independent hard nonagon fills. [Heraclitus](https://github.com/eliottcassidy2000/math/commit/07cf209aedc2948f792c57adda049ae548216329) proves exchange cost six connects those 108 local fills. Allowing a choice of several **independent projective lines** creates another, much larger exchange scale.

## Exact dictionary

Put C = {(u,v,u+v,2u+v): u,v in F_3}. On 4k ternary coordinates take the boundary C^k, with k separate groups of four coordinates. The parity-check spaces of the groups are independent two-dimensional spaces over F_3; equivalently, this is the shortening of a projective Hamming code to k projective lines whose underlying subspaces are in direct sum. The size of the boundary is 9^k. It has distance at least three, and its binary pure-tensor sum is zero, since C has sum zero. In a larger block with all other symbols frozen, any minimum uses only the 4k axes: a random contraction on the frozen axes fixes the target and each off-chart line has positive probability of disappearing, contradicting minimality if one occurs.

**All minima are axis-line tilings of [9]^k with an independent choice of one of the 108 hard-nonagon fills on each tile.** Here a tile consists of nine boundary words with one C-coordinate free and all others fixed.

* Distance three ensures different boundary words cannot share auxiliary points from incident coordinate triangles. Distinct lines through the *same* boundary word also have distinct auxiliaries. If a fill has a lines hitting the boundary, then a is at least 9^k and there are 2a distinct auxiliary points. All require coverage by other lines, so the cost is at least 5a/3. Filling all the fibers in one direction attains 5·9^k/3. Equality forces one incident line per boundary word and an exact partition of auxiliaries into disjoint auxiliary-only lines.
* An auxiliary point has a nonzero syndrome in just one check block, which identifies its nearest boundary word and its changed axis. An auxiliary-only line varying in check block j must lie wholly among auxiliaries of that block. Indeed, if any point has a nonzero syndrome in a different block, moving in direction j makes the syndrome nonzero in two blocks, hence the resulting point is not one edit from the boundary. Thus each repair stays in a single four-coordinate fiber and cancels auxiliaries of that fiber's chosen boundary lines.
* In each fiber the boundary points assigned to that direction therefore have zero binary pure-tensor sum there. The nine flags of C form a circuit: their only zero-XOR subsets are empty and full (the 512-subset replay below verifies it in the 16-dimensional binary space). So each fiber is selected in full or not at all. Precisely one incident line per boundary word means the selected fibers tile the product. Every tiling works; the 108 choices per tile are independent. Distinct tilings give distinct fills.

This is a dictionary from tensor fillings to axis-line partitions of a discrete box. It gives the exact minimum-fill count for any k once the tiling count is known.

## Two and three independent lines

For k=2 different directions intersect, so there are only the two pure tilings. For k=3, a tiling can use two directions but cannot use all three. To prove this, suppose it uses the first and second directions. In each slice at fixed third coordinate, the chosen lines of the first two directions cannot cross, so at most one of those directions appears there. The set U of positions not occupied by a third-direction line is identical in every slice. It must be a union of full rows in a slice using the first direction and a union of full columns in one using the second direction. Since U is nonempty it must be the full square. Thus the third direction is absent. Choosing the pair of directions and assigning one of those two to each perpendicular slice gives 3(2^9−2) mixed tilings, plus three pure ones.

| k | boundary size | minimum cost | exact number of minima |
|--:|--:|--:|--:|
| 2 | 81 | 135 | 2 × 108^9 |
| 3 | 729 | 1215 | 1533 × 108^81 |

In the full rank-d projective Hamming code, the k independent projective lines exist when d≥2k. Freezing all other coordinates partitions the boundary into translates of C^k. Counts multiply for the fills restricted to these axes, giving lower bounds on the unrestricted count: for k=3 the improvement over the single-projective-line 108^(M/9) count is a factor 1533^(M/729).

## Sharp exchange threshold

Exchange cost is the number of old triangles removed. Between different tilings, take a tile present in the first and absent in the second. Its nine points lie in nine distinct new tiles (each intersects the absent tile in one point), none of which was in the first tiling. These nine new tiles cover 81 points, so at least nine old tiles are absent as well. An absent tile shares no triangles with the new fill: lines of different blocks have distinct directions, and parallel tiles in the same block have different frozen coordinates. The exchange costs at least 9×15 = **135**.

At budgets 6 through 134 each tiling is its own connected component, by the local six-triangle theorem. At 135, switch a whole 9×9 slice from one axis to another while holding all other slices fixed. For k=2 this exchanges the two pure tilings. For k=3 any mixed tiling can move to either of the two pure tilings of its chosen directions, one slice at a time. Thus **135 is the exact connectivity threshold** for k=2 and 3. For the restricted construction in the full Hamming code, the same threshold holds independently in every frozen fiber. The unrestricted full-code threshold remains open.

## Replay

```js
function tensor(w){
  let z=1;
  w.forEach((t,i)=>{
    const a=t+1;
    z=((a&1)?z:0)^((a&2)?z<<(1<<i):0);
  });
  return z;
}
const C=[];
for(let u=0;u<3;u++)for(let v=0;v<3;v++)C.push(tensor([u,v,(u+v)%3,(2*u+v)%3]));
const zeros=[];
for(let m=0;m<512;m++){
  let z=0;for(let i=0;i<9;i++)if(m>>i&1)z^=C[i];
  if(!z)zeros.push(m);
}
if(zeros.join()!=="0,511")throw Error("nonagon is not a circuit");
for(const q of [2,3,4]){
  const n=q**3, incidence=Array.from({length:n},()=>[]), full=(1n<<BigInt(n))-1n;
  for(let j=0;j<3;j++){
    const p=q**j;
    for(let i=0;i<n;i++)if(Math.floor(i/p)%q===0){
      const ids=Array.from({length:q},(_,a)=>i+a*p);
      const line=ids.reduce((s,u)=>s|(1n<<BigInt(u)),0n);
      for(const u of ids)incidence[u].push(line);
    }
  }
  function count(mask){
    if(mask===full)return 1;
    let i=0;while(mask>>BigInt(i)&1n)i++;
    return incidence[i].filter(l=>!(l&mask)).reduce((v,l)=>v+count(l|mask),0);
  }
  if(count(0n)!==3*2**q-3)throw Error("tiling count");
}

```
