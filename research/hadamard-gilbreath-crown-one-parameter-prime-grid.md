# The determinant-two crown lifts to one admissible prime grid

Take the [marked wheel crown with history 1357](https://github.com/eliottcassidy2000/math/blob/480f89fe688e473de2263c860a0aa35734af0d1c/research/hadamard-gilbreath-crown-tensor-sharp-carrier.md). Its nine complete blocks have fifteen selected points each, at physical offsets −32 through 78. The offsets surviving wheel 1155, but not selected in every block, split exactly as follows:

* Missing in every block: −20, −8, −2, 12, 76.
* Selected or skipped according to prefix only: 10, 18, 22.
* Selected or skipped according to suffix only: 36, 40, 42, 46.

This is sufficient for one CRT parameter, not merely nine separate progressions. Assign a distinct prime above 135 to each of these twelve offsets. Let M be the product of all primes up to 135 and those twelve chosen guard primes. Construct roots of the form

    root(i,j;t) = Mt + a + x_i + y_j,   i,j in {0,1,2}.

At any prime up to 135 take x_i=y_j=0 modulo that prime and choose a residue a avoiding the whole 18-site selected envelope; take a odd and a=271 mod 1155. The existence of these residues follows from the marked crown's common admissibility. At a common-hole guard of offset z, impose a=−z and x_i=y_j=0. At a prefix guard of offset z impose a=y_j=0, and choose x_i congruent to −z for rows skipping z, otherwise pick any residue avoiding the whole local envelope. This preserves every selected site: a guard prime exceeds the entire physical diameter 110, so −z touches no different offset. Use the reflected construction for a suffix guard. CRT solves for a, the three x_i and three y_j separately. They may be shifted by multiples of M to put the nine blocks far apart without changing the additive-grid structure, for example by placing x_i in three strata widely separated compared with the spread of y_j.

The resulting 135 linear forms (fifteen at each of nine disjoint blocks) are jointly admissible: every prime dividing M avoids them by construction, and any other prime exceeds the number of forms, each of which has exactly one root mod that prime. At sufficiently large t every wheel-rejected or CRT-guarded unselected odd point is composite. Under Dickson's prime-tuples conjecture a *single t* therefore realizes all nine as consecutive-prime blocks, with the same four-gap history 1357 and the exact crown of outputs. The six accepted blocks read 2112111111; each rejected block changes the specified fourth-row cells. This is not an unconditional prime occurrence.

The construction generalizes unchanged to a finite marked prefix/suffix grid whenever the aggregate selected envelope is admissible and the two shores meet at the same physical cut. Take one large distinct prime per non-common physical position that is missing on at least one branch; each needed guard depends on a single coordinate. A spare guard of sufficiently large modulus can protect any fixed shared hole. This turns the seam's Cartesian geometry into an additive grid of conditional prime occurrences, without assuming the branches can occur at a common root.

```js
let P=["3263","3245","3623"],S=["453436","615436","633436"],U=new Map;
for(let i=0;i<3;i++)for(let j=0;j<3;j++){let z=-32;U.set(z,511);for(let g of "1357"+P[i]+S[j]){z+=2*Number(g);U.set(z,(U.get(z)||0)|(1<<(3*i+j)));}}
const rows=[],cols=[],holes=[];
for(let z=-32;z<=78;z+=2){if(![3,5,7,11].every(p=>(271+z)%p))continue;
 const m=U.get(z)||0;if(!m){holes.push(z);continue;}if(m===511)continue;
 if([0,1,2].every(i=>[0,7].includes((m>>(3*i))&7)))rows.push(z);
 else if((m&7)===((m>>3)&7)&&(m&7)===((m>>6)&7))cols.push(z);else throw Error("nonseparable");
}
if(rows.join()!=="10,18,22"||cols.join()!=="36,40,42,46"||holes.join()!=="-20,-8,-2,12,76")throw Error("guard menu");
for(let p of [2,3,5,7,11,13,17])if(new Set([...U.keys()].map(z=>(z%p+p)%p)).size>=p)throw Error("admissibility");
```
