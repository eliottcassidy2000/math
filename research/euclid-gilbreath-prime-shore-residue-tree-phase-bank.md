# A residue-tree law for full binary prime-shore cubes, with all twenty actual phase witnesses

This supplies a prime-adjacency test for the [signed versus XOR binary-shore models](https://github.com/eliottcassidy2000/abstract-structures/blob/40df35e4bce3dcab25abfd35fcbbbe83d42d4512/abstract-concepts/gilbreath-binary-shores-xor-exact-adaptive-fixed-gap.md). It does not prove Gilbreath.

## Exact local structure: prime phases are controlled by tree components

Fix an anchor offset a_0, and n ordered slots, each with two possible integer offsets a_i^0,a_i^1; select one from every slot. At an odd prime p, form the multigraph on residues F_p with one edge for each slot, joining its two possible residues, and a loop at the anchor's residue. A slot with equal residues is a loop (still a distinguishable physical choice). Empty residues are isolated vertices. An orientation here means simply choosing one endpoint of every edge, with a loop selecting its own vertex.

For a selected tape, a translation t mod p is safe iff its negative residue −t is not selected. Then:

* Every binary tape has some safe phase mod p **iff** the residue multigraph contains at least one component that is a tree (isolated vertices included).
* A bank S of safe-phase candidates works for **every** tape iff the negative residues of S contain the entire vertex set of some tree component.
* Consequently the exact minimum bank size is the number of vertices of the smallest tree component. The minimum banks are precisely the vertex sets of the smallest trees, negated.

Proof. A tree on k vertices has k−1 edges, so every selection of its edges misses at least one vertex. Moreover any particular vertex may be made its sole missed vertex by rooting there and selecting the child endpoint on every edge. A connected component that is not a tree has a spanning unicyclic subgraph (loops and double edges count as cycles); choose endpoints cyclically on the cycle and outward along the attached trees. This covers every vertex. If a proposed bank contains no whole tree, choose a root outside the bank in each tree and cover the non-tree components. Every residue of the bank is now selected, so that bank fails. This proves all three claims without an independence approximation or an assumption that p is large.

Across all primes the full cube of choices is admissible iff each prime residue graph has a tree component; primes exceeding n+1 are automatic by the number of selected offsets. A single phase may work for the whole cube only when each corresponding graph has an isolated vertex. Thus “all tapes separately admissible” is strictly weaker than “common wheel phase”. This refines the guarded prime-tuple methods previously used for [two-residue shores](https://github.com/eliottcassidy2000/math/blob/dba52210f48b7f0c4d85c6029a4b635ee8533ef5/research/riemann-gilbreath-two-residue-shores-positive-runs.md).

## An actual prime cube with no single mod-5 phase

Use five consecutive primes with offsets

    0, 6+6x1, 18+6x2, 48+6x3, 78+6x4,   xi∈{0,1}.

Modulo 5 the anchor is the loop at 0, first slot an edge 1–2, remaining three slots parallel edges 3–4. The unique tree component is 1–2, hence minimum translation-phase bank is {3,4}. Modulo 2 and 3 all offsets are zero; primes >=7 cannot be fully covered by five offsets. Full admissibility is exact, but no one mod-5 translation works for every tape.

Here the prime lifting is unconditional and finite, not merely a Dickson prediction. A sieve through 10,000,000 gives a consecutive-prime block for **every** one of the 20 arithmetically permitted (tape, translation phase) pairs. The table records the first prime; the remaining four are the formula above, with the rightmost digit of the mask equal to x1.

| mask x4 x3 x2 x1 | p0=1 mod5 | 2 mod5 | 3 mod5 | 4 mod5 |
|---|---:|---:|---:|---:|
| 0000 | 3582101 | — | 6470753 | — |
| 0001 | 1193351 | — | — | 9522559 |
| 0010 | — | — | 1273933 | — |
| 0011 | — | — | — | 1377269 |
| 0100 | — | — | 3751003 | — |
| 0101 | — | — | — | 342679 |
| 0110 | — | — | 2196143 | — |
| 0111 | — | — | — | 406969 |
| 1000 | — | — | 1109903 | — |
| 1001 | — | — | — | 4041419 |
| 1010 | — | — | 3496853 | — |
| 1011 | — | — | — | 2166029 |
| 1100 | — | — | 2368853 | — |
| 1101 | — | — | — | 459829 |
| 1110 | — | 5031017 | 3132653 | — |
| 1111 | — | 1624057 | — | 1307809 |

The dash cells are forbidden by the wheel, not missing in this finite search. In phases 1 and 2, x2=x3=x4 are forced to 0 and 1 respectively; x1 remains free. In phases 3 and 4, x1 is forced to 0 and 1 respectively; the other three bits are genuinely unrestricted. The observed largest first prime in the table is 9,522,559.

Replay:

```js
const N=10000000,a=new Uint8Array((N>>1)+1);a[0]=1;
for(let p=3;p*p<=N;p+=2)if(!a[p>>1])
  for(let j=p*p;j<=N;j+=2*p)a[j>>1]=1;
const base=[0,6,18,48,78],
 found=Array.from({length:16},()=>Array(5).fill(null)),last=[];
for(let p=3;p<=N;p+=2)if(!a[p>>1]){
  last.push(p);if(last.length>5)last.shift();if(last.length<5)continue;
  let b=0,ok=true;
  for(let i=1;i<=4;i++){
    let d=last[i]-last[0]-base[i];
    if(d!==0&&d!==6){ok=false;break;}
    b|=(d===6)<<(i-1);
  }
  if(ok&&!found[b][last[0]%5])found[b][last[0]%5]=last[0];
}
if(found.flat().filter(Boolean).length!==20)throw Error("phase coverage");
console.log(found);
```

## Connection to the current one-lie bounds

A normalized span query between prime indices i,j is exactly (p_j−p_i−(a_j−a_i))/6=x_j−x_i, with x0=0. Thus the formal four-unknown cube, even for a signed adaptive comparison protocol, is realized by genuine consecutive-prime windows if the absolute start phase is forgotten. It is not legitimate to eliminate tapes purely because the union of their prime offsets covers a residue field. If a trusted mod-5 phase is supplied, it reduces the model to either one or three unknown bits; each of the corresponding subcubes is likewise fully realized. In the latter case the one-lie six-read lower bound follows from the [bridge capacity](https://github.com/eliottcassidy2000/math/blob/7fe43f1f18a72352738a95ca48db0afaf1f6d79e/research/euler-gilbreath-one-lie-two-constant-tapes-exact-budget.md) even with known copies. In the former case three comparisons to known references decide it by majority. This is a literal finite prime example of the price of an omitted absolute phase, not a lower bound when arbitrary primality or start-number queries are permitted.

## Three archive connections

- [S126's six-cell Rule150 observer refinement](https://github.com/eliottcassidy2000/math/blob/5bf3f7722a07f99b492de31115f275bcec95ccb0/00-navigation/S126.md): retaining complement/reflection information changes the required observer. Here absolute phase refines the exact signed comparison cube; its possible values depend on the whole tape.
- [S143's common multiquadratic character action](https://github.com/eliottcassidy2000/math/blob/5bf3f7722a07f99b492de31115f275bcec95ccb0/00-navigation/S143.md): preserve a common frame rather than independently choosing a gauge for each read. Here a common frame is an omitted residue of the whole union, whereas a phase bank allows the frame to vary with the tape.
- [S222's L-leg versus two-diagonal tiling growth](https://github.com/eliottcassidy2000/math/blob/5bf3f7722a07f99b492de31115f275bcec95ccb0/00-navigation/S222.md): equal cell counts can encode distinct structures. In the residue graph an isolated residue, a one-edge tree and a doubled edge differ in bank cost even if their raw offset-count statistics are similar.

Next: search larger marks with several independent residue-tree obstructions across primes; do not assume that per-prime minimum banks tensor without common tape witnesses. No leading-wall or infinite-prime claim is made.
