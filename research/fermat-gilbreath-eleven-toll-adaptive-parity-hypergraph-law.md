# Adaptive fault budgets of a monotone toll certificate

The [eleven-read jump at prime 6,532,073](https://github.com/eliottcassidy2000/math/blob/d9e8da3f2784af66443dc67339eb8279aeb71e08/research/gilbreath-five-bit-eleven-read-jump-at-6532073.md) has eight singleton tolls and three disjoint alternatives of sizes 2,3,2. Independently sieving the primes and calculating the relevant 32 rows gives the 15 values (in source order P,A,B,C,D):
```
33 35 33 34 32 / 33 37 / 42 33 32 / 32 33 / 32 32 32
```
All are between 32 and 63. A full restoration therefore corresponds to one additional bit. The prior paths and sufficiency checks entail the exact certificate predicate on this menu: all eight singleton flags equal one and at least one flag in each alternative block equals one. (Other tolls are left at their trusted low five bits.) There are 63=3·7·3 valid assignments. This note does not rerun the original long path certificate.

One wrong answer to an XOR query, not a changed prime or a corrupted low tape:
| Requirement | Fixed arbitrary XOR | Fixed ≤2-local XOR | Adaptive with repeat | Adaptive without repeat |
|---|---:|---:|---:|---:|
| Actual all-one versus every invalid assignment | 15 | 18 | 13 | 14 |
| Full classification of all assignments | 20 | 24 | not claimed | not claimed |

The adaptive constructions are themselves at most two-local. For comparison, the [concurrent six-toll cycle result](https://github.com/eliottcassidy2000/math/blob/5d31f403355b32c4a7c95926a043282623d95996/research/gilbreath-six-toll-sharp-adaptive-cycle-readout.md) gives 8 and 9. Here is a general extension to arbitrary monotone CNF certificates and a sharp no-reread criterion independent of disjointness.

## General hypergraph law

Let H be a nonempty family of nonempty clauses on n flags. In difference coordinates from all-one, bad means the support contains some clause. Let τ be the transversal number, G the set of good differences (including zero). A noiseless parity verifier needs exactly τ rows: if its rank is r, choose r pivot columns. There is a kernel word having all nonpivot coordinates one, by solving for the pivots. If any clause avoids the pivots, that word is bad. So the pivots hit every clause, r≥τ. Reading a minimal hitting set suffices.

For one wrong reply the optimal unrestricted adaptive count is τ+2. Along the honest all-zero discrepancy path, the linear bank must give every bad difference response weight at least two (otherwise one lie could mimic this path). Puncturing one row still separates zero from bad; hence this honest path has length at least τ+1. If its total allowed budget is only τ+1, its prefix of τ cannot have bad distance two. There must be a bad difference whose response has weight one in that prefix and differs at the final row, since the full bank has bad distance at least two. Flip the final reply on the actual zero input; the resulting transcript also comes from that bad input with one earlier lie. Impossible.

Upper bound: pick τ flags hitting all clauses and put them with a ground vertex of known difference zero around a cycle. Read the τ+1 edge XORs (for τ≥2; at τ=1 use two repeats). Every bad difference gives a nonzero even-weight cycle report. No discrepancy certifies, two or more reject the actual zero. With exactly one discrepancy at an edge, either the all-zero input had its one lie there or a bad input had its lie at a different position and truthfully disagrees at this edge. Recheck that XOR once, which decides. If no XOR can be reread and n>τ, use an unused flag as third vertex; query the two other sides of the triangle and XOR them. Both answers are truthful when a single initial discrepancy has occurred, for either promised target. Thus τ+3 suffices without repetition for τ≥2.

### A general sharp no-reread condition

If
```
|G| < (τ+2)·2^(n−τ−1)
```
and τ≥2, n>τ, the no-reread budget is exactly τ+3.

Suppose a strategy has budget τ+2. Along the honest all-zero path a prefix of length τ+1 must have bad distance ≥2: if not, there is a bad word within one mismatch of that prefix and the final query cannot resolve a final lying reply (or the honest path stops too soon). Write A for this prefix bank. Rank ≥τ. If rank τ+1, all unit image cosets, as well as its zero coset, would lie in G, giving at least (τ+2)2^(n−τ−1) good points, contrary to the assumption. Thus rank τ.

Every nonzero image coset has a bad point. Otherwise its union with ker A (which is wholly good) is a larger linear subspace of good differences, contradicting the minimum rank τ just proved. Therefore the image is a length-(τ+1), dimension-τ code of distance two, necessarily the even parity code. (Its one parity-check vector must have no zero coordinate.)

Now let the last reply of that prefix be wrong for the zero input. For each earlier coordinate j, the coset with image e_last+e_j contains a bad point compatible with this transcript, using its one lie at j. A single final query Q must be zero on zero and one on *all* those bad points. If Q is nonzero on ker A, each of the τ disjoint cosets has half its points with Q=0; all these must be good. Adding the zero coset gives at least 2^(n−τ)+τ·2^(n−τ−1) good points, excluded. So Q factors through A. Since the τ vectors e_last+e_j form a basis of the even code, Q equals its last coordinate identically, forbidden by the no-reread rule. This proves the lower bound. The condition uses only the good-set size, not individual clauses.

Here n=15, τ=11, |G|=63<104. The two-local feedback budgets are exactly 13 and 14. For the six-read case n=7,τ=6,|G|=3<8.

## Fixed banks and full classifier

For disjoint blocks, restrict differences to be constant on each block. Every nonzero difference there is bad; this gives a linear code of dimension τ. Conversely select one flag per block and encode them. At τ=11, distance three needs 15 bits: 2^11(1+14)>2^14 and the binary [15,11,3] Hamming code attains length 15.

For two-local checks use an undirected edge between flags, or ground for a singleton. Contract each disjoint alternative block in the lower-bound restriction. All cuts of the resulting 12-vertex graph need size ≥3, so singleton cuts imply at least 18 edges. A 12-cycle with six opposite chords has edge connectivity three: any cut of size two on the cycle must bound a contiguous proper arc and some opposite chord crosses. Use one flag per block in this construction.

Full classification is stronger. Since |G|=63 is odd, no nonzero translation can preserve it (each orbit of a nonzero translation is a pair). Every nonzero input difference therefore crosses from good to bad somewhere, and the fixed response map must have minimum distance three on all 15 bits. The sphere bound excludes length 19; length 20 is a shortened [31,26,3] Hamming code. For two-local checks the same cut argument on 16 vertices gives 24, attained by a cycle with opposite chords. Even noiseless full adaptive classification needs 15 reads: an accepting leaf of less than 15 parity constraints has an even number of inputs, and all accepting leaves partition a set of odd cardinality.

## Replay of feedback (star-version instead of cycle)

The following checks all 490,590 cases of zero or bad input and all possible single-error positions in the 14-read no-reread direct-plus-parity method. A cycle yields the same cost with fan-in at most two.
```js
const n=15,blocks=[[0],[1],[2],[3],[4],[5],[6],[7],[8,9],[10,11,12],[13,14]],H=blocks.map(b=>b[0]);
const mask=H.reduce((a,i)=>a|1<<i,0),qs=H.map(i=>1<<i).concat([mask]),j=9;
const par=x=>{x^=x>>>8;x^=x>>>4;return (0x6996>>(x&15))&1};
let good=0,count=0;
for(let x=0;x<1<<n;x++){
 let bad=blocks.some(b=>b.every(i=>x>>i&1));if(!bad)good++;if(x&&!bad)continue;
 let y=qs.map(q=>par(q&x));
 for(let err=-1;err<qs.length+2;err++){
  let r=y.map((v,i)=>v^(i===err?1:0)),ix=r.flatMap((v,i)=>v?[i]:[]);
  let accept=ix.length===0;
  if(ix.length===1){
   let u=par(x&(1<<j))^(err===qs.length?1:0),v=par(x&(qs[ix[0]]^(1<<j)))^(err===qs.length+1?1:0);
   accept=(u^v)===0;
  }
  if(accept!==(x===0))throw Error(`${x},${err}`);count++;
 }
}
if(good!==63||count!==490590)throw Error("census");
```

## Archive cross-links
- [Project03 binary root reports](https://github.com/eliottcassidy2000/math/blob/d52505cd8ab91ca9393ad8691da203ce1a1f44a1/research/project03-binary-three-root-adaptive-four-errors.md): keeping the actual reply alphabet, not only a convenient binary subgame, is essential. Here the binary toll flags really are physical additional bits.
- [Primitive hexagon frieze height census](https://github.com/eliottcassidy2000/math/blob/169bf04c236bbc9ef203acdff19aba50e11039c4/research/integer-optimal-hexagon-primitive-height-census.md): rational profiles must clear exact denominators; similarly a formal parity relation must be converted into distinct physical reads before claiming its cost. This is a methodological analogy, not a shared theorem.
- [Petersen matching-intersection diagnostic](https://github.com/eliottcassidy2000/math/blob/e2b5849ace678f545aa7c06c98b0a0022e5edd31/research/shared-edge-cycle-randomized-one-erasure-exact-budget.md): a lost edge can require two fresh edges even when abstract information needs only one. The triangle repair above realizes that distinction for a different fault model.

The finite prime-2 wall certificate is made more economical and auditable. Nothing here supplies the missing tolls from primitive prime residue data or bounds their number forever.