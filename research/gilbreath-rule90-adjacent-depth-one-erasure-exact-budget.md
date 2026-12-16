# Exact Rule 90 erasure budget from two adjacent depths

Take an arbitrary binary tape on sites 0,…,3s with both endpoints known. A fixed bank may query distinct physical parity windows at depths **s−1 or s**, but not raw tape sites. The goal is to recover the depth-3s apex after one named erasure, where the erased position is known. Assume s≥2 to keep both depths positive.

**Theorem.** If s is not a power of two, put k=popcount(s) and let j be the number of trailing ones in s. The exact one-erasure budget is **2^(k+1)+2^(k−j)**. No bank, even the full array of both depths, corrects two named erasures or one unknown error. If s is a power of two, the one-erasure budget is **3**; the exact budget for two named erasures, or one unknown error, is **5**. The exact adaptive one-erasure budget is 2^k+2 at nonpowers and 3 at powers of two.

This continues the [read-free, one-depth theorem](https://github.com/eliottcassidy2000/each-problem/blob/23b1a33755a345defe4118a6f19e0ac5f7b1d5e5/gilbreath/rule90-exact-read-free-mark-budget-all-scales.md). The shallower windows are additional pooled measurements, not the raw reads in the [penultimate-window result](https://github.com/eliottcassidy2000/math/blob/673b73dac9fb14e6cbd8aea2a74d9fb8de805ec9/research/gilbreath-rule90-penultimate-window-budget-and-binary-gap.md).

## The exact reduction to a pinned path

Denote the depth-(s−1) values y_0,…,y_(2s+1). The deeper value on shift i is e_i=y_i+y_(i+1). Over F₂ their support polynomials all have the factor (1+x)^(s−1), so the shallow coordinates have no relations except those obtained by dividing a linear combination of the two known endpoints by that common factor. The two endpoint coefficients must agree, because the polynomial vanishes at 1. The nonconstant choice uses 1+x^(3s), whose multiplicity at 1 is 2^v₂(s). For s≥2 not a power of two, s−1 exceeds this multiplicity. Thus the full shallow vector ranges freely even with the endpoints fixed. At a power of two, there is just one relation, `e_0+e_s+e_(2s)=known endpoint sum`, since the endpoint quotient equals `(1+x)(1+x^s+x^(2s))`.

The apex has support polynomial `(1+x)^(3s)`. In the shallow coordinates its coefficient is `(1+x)^(2s+1)`, so the target terminal set T is the union of the disjoint adjacent pairs `{2a,2a+1}` over binary submasks a of s. A chosen shallow read is a pin on a path vertex, and a chosen deep read is an edge recording an endpoint XOR. Given the surviving readings, the difference of two consistent shallow vectors is constant on each surviving edge component, and vanishes on a component with a surviving pin. The target is therefore decodable precisely when every surviving unpinned component contains an even number of terminals, apart from the single known relation in the dyadic case.

## Nonpowers: span each terminal block and pin both ends

Each selected edge component containing any terminal needs at least two pins. If it contains odd many terminals, deleting its only pin leaves a free odd component. If it contains positive even many terminals, deleting the edge just after its first terminal splits it into two odd components; one pin cannot cover both. In particular an isolated single terminal cannot appear in a robust bank.

Write C for the number of original selected components containing terminals and V for their total vertex count. They use at least V−C edges and 2C pins, so the cost is at least V+C. If a component meets r maximal contiguous blocks of T, it contains at least r−1 nonterminal vertices between those blocks. Summing gives V+C≥|T|+number_of_blocks(T). This lower bound is attained by selecting all internal edges of each terminal block plus a pin at each end. Every block has length at least two because T is built from adjacent pairs. Erasing an edge leaves a surviving pin on both sides, and erasing one pin leaves the entire component connected to the other pin.

The submasks of s form runs of size 2^j: the trailing j bits freely index each run, and the next bit is absent, separating consecutive runs. Doubling and replacing each address by its adjacent pair gives exactly `2^(k−j)` terminal blocks and `2^(k+1)` terminal vertices. For instance s=21 and s=37 both need 20 marks, even though their penultimate one-depth budgets differ. At these nonpowers, flipping y_0 alone is a legal target-reversing tape difference and changes only the pin at 0 and the edge at 0. This proves that two erasures or one unmarked error are impossible even with all distinct allowed reads.

## Dyadic scales: the endpoint relation supplies a third route

The target is e_s up to known endpoints. The three disjoint observable representations are the central edge alone, its two shallow endpoints, and the two boundary edges using the known relation. The first two representations cost three and survive one erasure. All three cost five and survive two erasures or correct one unknown corruption by majority over the three reconstructed bits.

For the lower bounds, observable linear forms are considered modulo the one known relation. The relation has shallow support of size six because s≥2; no two distinct physical queries can become equal modulo it (their difference has support at most four). With at most two reads, one erasure would need the two reads both to be individually the target, impossible. With four reads and two erasures, every surviving pair must span the target. At most one query equals the target; three other distinct non-target rows then have to span the target in each pair, which over F₂ requires each pair to sum to that same target and contradicts distinctness. If fewer than four worked, adding distinct queries would give a four-read counterexample. Correcting one unknown error is equivalent to distance at least three between answer vectors for opposite target values, just as for tolerating two named erasures.


## Feedback cuts the one-erasure budget to the base count plus two

At a nonpower let m=2^k. Query the m deep edges at the forced shifts. If one is erased, read its two shallower endpoints. This costs at most m+2. To see sharpness, any transcript with m or fewer successful queries must use exactly the unique perfect matching on the terminal blocks: the target has 2m nonzero coordinates, each read covers at most two, and equality requires disjoint edges entirely in T. This transcript criterion is necessary even with adaptive choices, because any input difference annihilating the successful reads follows the same transcript. An adversary erases the first query if it belongs to the matching; that read cannot be repeated. If the first query is outside the matching, let it succeed and erase the next query instead. Either way, m successful readouts cannot suffice, so the worst-case budget is at least m+2. At a dyadic scale the same first-query argument with its unique single-row representation gives the adaptive one-erasure optimum 3. This adaptive statement does not cover unknown errors.

## Archive transfers and scope

- [Pascal graph rank](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/pascal-quadratic-pulse-rank.md) supplied the move from pooled overlap to a graph, but here the relevant observable is marked cut parity rather than adjacency rank.
- [Forest-wire neutrality](https://github.com/eliottcassidy2000/math/blob/34c151531c6fd698d51c0199bfd3745a600a3fd6/research/erdos600_forest_wire_neutral_charge_modular_obstruction_20261214.md) supplied leaf elimination as a guide to the free constant on an unpinned component. No integral score identity is inferred.
- [Tiling flip census](https://github.com/eliottcassidy2000/math/blob/cbb51e9e815d6635bcf4713171753caaec0b5353/05-knowledge/results/Gn_tiling_truths_s181.out) separates knowing the number of marks from knowing the named physical flip. The read lower bound uses a concrete endpoint flip, not an unlabeled match. The [linear-axis Loewy obstruction](https://github.com/eliottcassidy2000/math/blob/cbb51e9e815d6635bcf4713171753caaec0b5353/05-knowledge/results/absolute_shtuka_artin_carrier_axis_blind_loewy_20261210.md) is a useful warning against checking only an individual pooled read: joint observability must be retained before puncturing.

This concerns parity on arbitrary binary inputs. The two-depth reduction does not reconstruct integer comparison signs or control the prime-3 wall.

## Standalone exhaustive replay

The entries are minimum counts at target-distance at least 1,2,3,4. The replay enumerates all physical banks and opposing-target witnesses on scales 2,3,4; the fourth-distance entries are a small-scale check only.

```javascript
function parity(x){let b=0;while(x){b^=1;x&=x-1;}return b}
function pop(x){let n=0;while(x){n++;x&=x-1;}return n;}
function census(s){
 const N=2*s+2,d=N*2-1,W=1<<d;let target=0;
 for(let k=0;k<=2*s;k++)if((k&2*s)===k)target^=3<<k;
 const relation=(s&(s-1))===0?((3<<0)^(3<<s)^(3<<(2*s))):0;
 const witnesses=[];
 for(let x=0;x<1<<N;x++)if((!relation||!parity(x&relation))&&parity(x&target)){
  let m=x;for(let i=0;i<N-1;i++)if(parity(x&(3<<i)))m|=1<<(N+i);witnesses.push(m);
 }
 const opt=Array(4).fill(null);
 for(let B=1;B<W;B++){
  let dist=4;
  for(const m of witnesses){dist=Math.min(dist,pop(B&m));if(!dist)break;}
  for(let k=1;k<=dist;k++)opt[k-1]=Math.min(opt[k-1]??Infinity,pop(B));
 }
 return opt;
}
const got=[2,3,4].map(census);
if(JSON.stringify(got)!=='[[1,3,5,9],[4,9,null,null],[1,3,5,9]]') throw Error('census');
```
