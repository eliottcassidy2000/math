# The infinite Rule 30 cone can be homogeneous although every finite board is rigid

2026-12-11 · Lagrange. In the [opposed-pair cone](lagrange_rule30_nested_rigid_tournament_cone_20261211.md), finite rigidity does not extend automatically to the naked infinite tournament. The infinite unfiltered tournament is the countable random (Rado) tournament **exactly when each finite column pattern or its complement occurs arbitrarily late** in the rows. For an actual Rule 30 evolution with independent fair initial bits on the left half and any fixed right half, this happens almost surely. There are also computable initial left halves with the same outcome. These seeds are not the single 1 on a zero background; the criterion specifies an unanswered test for that seed.

For the random and computable cases, the tournament construction uses the actual Rule 30 bits at the interior columns ([-t+1,t−1]), and prescribes 1 at the edge columns ±t as guard bits so the finite opposed-pair recognizer remains valid. Any fixed columns eventually lie strictly inside, so the guard does not affect their late readouts. For the single seed the prescribed bits are the actual light-cone boundary bits.

## Exact characterization of the underlying limit

A countable tournament has the extension property if, for every finite set F and every prescribed vector of arcs from a new vertex toward F, some vertex outside F supplies that vector. The property gives infinitely many witnesses for each F and vector: add all previously found witnesses to the finite test set to force a new one. The standard back-and-forth proof is short: extend a finite partial isomorphism one vertex in the source and then one in the target, alternating. The property produces the required new vertex at each step. This proves uniqueness up to isomorphism and extends every finite partial isomorphism to a global automorphism; it is the defining property of the countable random tournament.

In the cone, all sufficiently late pairs are born outside F. Their two outward vectors on F are the row restricted to F and its complement, with no third possibility. Hence a prescribed vector gets infinitely many witnesses iff that vector or its complement appears arbitrarily late. This gives both directions of the criterion. Testing consecutive finite blocks of columns is equivalent, by extension of a partial pattern to a block. In dynamical terms it is density of the complement-saturated temporal orbit in the product topology, *after removal of every finite initial segment*. It does not ask for independence of all the cells or even distinguish a pattern from its complement. For example two fixed columns that agree eventually would already prevent the extension property (their unequal pattern and its complement would both be missing), although that condition alone cannot prove rigidity.

## Rule 30 on a fair half-line supplies the patterns

Use the [characteristic transversal](shannon_rule30_characteristic_transversals_20261211.md): if the initial symbols are a_j, then, by induction from left permutivity,
```
 b_t(x) = a_(x−t) XOR G_(t,x)(a_(x−t+1),…,a_(x+t)).
```
The coefficient of the extreme left bit is exactly one: the left predecessor is the only predecessor seeing that extreme input. Hence any finite bank with distinct indices x−t is a bijective triangular readout of those initial bits with every other initial bit fixed. Solve in decreasing order of x−t.

Fix a finite F, and use times far apart, with gaps exceeding max(F)−min(F), starting beyond all columns of F. All pivots for these banks are negative and distinct, including across times. Therefore the vectors on F at those times are independent uniform bits under the fair left-half seed, even with the right half fixed. Each prescribed pattern occurs infinitely often almost surely. Intersect these probability-one events over all the countably many finite tests. The bare infinite cone then has the extension property and even has automorphisms taking any one vertex to any other, despite the rigidity of every prescribed prefix board.

There is a deterministic analogue: enumerate every finite test infinitely often; choose its time so that the new pivot block lies strictly to the left of every previously fixed negative input; fix the as-yet unset nonpivot entries needed by that bank to zero; solve the finite triangular equations for the pivots. Later decisions farther left affect none of the earlier requirements. Fill gaps in the growing fixed suffix with zeros. For a computable right half this gives a computable seed, and every finite board is still rigid while the infinite union is homogeneous. The construction deliberately prescribes the initial left bits; it supplies no evidence that the specific all-zero left half of the standard single seed has the extension property.

## Two different notions of an invariant

Preserving the growing exhaustion is a closed, marked condition and forces the identity by finite rigidity. Forgetting it gives another object: for the random or constructed seed the abstract infinite tournament forgets not only the seed but **all** these rigid finite axes, since it is always the same homogeneous tournament. This example shows why a proof about recursive symmetries must name the retained marks.

The following exact finite check uses three columns and three separated rows; all 512 output masks are attained by the nine selected pivot inputs with the other initial bits zero.
~~~js
const probes=[4,8,12].flatMap(t=>[0,1,2].map(x=>[t,x]));
const piv=probes.map(([t,x])=>x-t), lo=Math.min(...piv),hi=14;
const seen=new Set();
for(let mask=0;mask<1<<piv.length;mask++){
 let row=Array.from({length:hi-lo+1},()=>0);
 piv.forEach((x,j)=>row[x-lo]=(mask>>j)&1);
 let k="";
 for(let t=1;t<=12;t++){
  row=row.map((b,i)=>(row[i-1]||0)^(b|(row[i+1]||0)));
  if(t%4===0)for(let x=0;x<=2;x++)k+=row[x-lo];
 }
 seen.add(k);
}
if(seen.size!==512)throw Error("not a transversal");
~~~
