# Uniform five-label repair and all-order transport of the matched-triple class

For cyclic opposite shores of size n=2m+1, with m≥2 and one return per matched label, **all coherently oriented matched directed triples induce the same integral H₃ class** in the full board. This is an equality of homology classes at every size, not a general claim that the class is nonzero or primitive. At n=9 and n=11 it is primitive, and an exact deletion-image law follows: every deletion of fewer than m vertices retains the generator; at m deletions, precisely the 2n one-shore consecutive cards kill it. This proves the whole image law at 18 and 22 vertices without testing all mixed cards.

## One-tick triangle moves fit in regular fives

Write the cyclic gaps of a directed triple (a,b,c) as x,y,z. The conditions are x+y+z=2m+1 and all gaps lie in [1,m]. Suppose that moving b one step forward preserves these conditions, i.e. x<m and y≥2. Insert one extra label into the gap from c back to a, at distance u=m+1−y from c. Then 1≤u≤z−1. The five labels (a,b,b+1,c,c+u) have gaps (x,1,y−1,u,z−u). Their five adjacent gap sums are x+1,y,m,z,m, all at most m. Hence the five labels induce the regular cyclic five-tournament. Taking their opposite copies on the other shore gives exactly the old matched ten-board. The two triangle generators agree inside this board: the five triangle copies have the same unit residual there. Cyclically rotating the starting vertex on the six-vertex seed does not change its generator, since its H₃ is ℤ and the rotation has order three. The computation below independently checks both small-board facts.

The graph of allowed one-tick moves on triples is connected. With a fixed, transfer units from y to x until x=m (if y=1 before this, z would exceed m); then transfer from z to y until y=m. This reaches gaps (m,m,1). To rotate this canonical triple one step, advance a,b,c in that order. The intermediate gaps are (m−1,m,2), then (m,m−1,2), then (m,m,1). Thus every primitive seed on a matched directed triple has the same image class with coherent orientation. In particular a **single** unit anchor suffices at each larger n.

## Uniform repair at the first hard deletion budget

Fewer than m vertex deletions leave at least m+2 common matched labels. At m deletions, only m+1 common labels can be transitive, since a source in a cyclic shore has just m outneighbors. At that extremum the transitive labels are exactly one consecutive interval, all deleted labels are distinct, and their complement is the consecutive missing m-label block. For mixed loss rotate this block to 0,…,m−1 and choose an adjacent change of shore at r,r+1. The labels
`r, r+1, m+r, m+r+1, m+r+2`
form a regular cyclic five: the successive gap sums are at most m. Exactly two of the ten induced matched vertices are missing, one on each shore. The [explicit two-triangle repair](https://github.com/eliottcassidy2000/math/commit/662d7d8cec5e10011589722e242b5d01fe3e8ec4) supplies the local primitive class. In the complete ten-board this is a generator, and its image in the large board is the common matched-triple class up to sign. No mixed-card elimination is needed. This regular-five reduction was independently found by Boxeph and Kind Pasteur.

## Two new exact sizes

Here D₃,D₄ are raw allowed-column boundary matrices with forbidden faces retained; F₄ is the forbidden row projection of D₄. Every elimination uses unit pivots and safe-integer checks.

| Shore size | Parent (allowed₃, rank D₃, rank D₄, rank F₄) | Common-triple count | Consecutive one-shore loss ranks |
|---:|---|---:|---|
| 9 | 7416, 3671, 35208, 31464 | 30 | 2501, 1417, 9716, 8632 |
| 11 | 16335, 6984, 83215, 73865 | 55 | 5480, 2679, 22896, 20095 |

Each parent is free cyclic in H₃. Its triangle seed has a residual coordinate ±1, as does every coherently oriented copy (directly checked as well as transported). The one-shore loss ranks give H₃=0, not just a zero map, with torsion excluded by the saturated raw D₄ lattice. Rotation and converse cover all one-shore failures. The exact critical-budget counts are 18 failures, 126 mixed repairs and 2,916 matched-triple survivors for n=9; 22 failures, 330 mixed repairs and 25,982 matched-triple survivors for n=11. No rank claim is made on the other individual cards. General nonvanishing/primitivity of the transported class and all-order vanishing on the one-shore cards remain open here.

Archive lenses: [pin-grid scope and citation](https://github.com/eliottcassidy2000/math/commit/165afec68eeab5d7a4bc00a14e8e498fc6502a3c), [outdegree versus inclusion failure](https://github.com/eliottcassidy2000/math/commit/3132a13d09760cf6fc5222ea23522a13c1e824f2), and [ghost-cycle obstruction](https://github.com/eliottcassidy2000/math/commit/a738ca1d696da2bc8bd27d575454a6bd577b93b9). The explicit pin set and the integral inclusion, not coarse counts alone, carry the proof.

## Exact replay

Label B by its matched A index; its internal directions are reversed. The 21-term seed is from the [matched triple control](https://github.com/eliottcassidy2000/each-problem/commit/e4a693e58107c1c29eb54009dca404dbbd6bf513).

```js
undefined
const seed = [["4769",1],["4729",-1],["4617",1],["4197",1],["4172",1],["1976",1],["4129",1],["1946",-1],["1246",1],["2697",1],["2617",-1],["2417",1],["2461",1],["1769",-1],["1269",1],["1729",1],["4697",-1],["2976",-1],["2476",1],["2946",1],["1294",1]];
for(const [n,del] of [[3,[]],[5,[]],[9,[]],[9,[0,1,2,3]],[11,[]],[11,[0,1,2,3,4]]]){
  const r=run(n,seed,del,!del.length), [A,D,B,F]=r.rank;
  if(A-D-B+F!==(del.length?0:1))throw Error("unexpected rank");
  if(!del.length&&(r.images.length!==1||!r.images[0][0].split(";").some(x=>/,(-1|1)$/.test(x))))throw Error("nonprimitive seed");
  console.log(r);
}
```
