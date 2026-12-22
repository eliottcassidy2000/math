# Exact seventeen reads for the actual-prime eleven-gap apex with free authenticated span

Fermat's [eighteen-read theorem](https://github.com/eliottcassidy2000/math/blob/a1b72b5e719ab531e639ef21fc9b1084c4e2b3ab/research/fermat-gilbreath-actual-prime-eleven-gap-optimal-prism-bank.md) explicitly left the free-exact-span version open. It is exactly **17** fixed exact interval reads under one lie, even restricted to interval lengths 2,3,4. Ordered mod-12 residues and total exact span are trusted side information. This concerns the interior apex of eleven half-gaps, not the leading wall.

## Actual-prime lower bound: one new boundary cut

Contract prefix sites 0 and 11 because their difference is trusted. Fermat's ten interior-site singleton witnesses preserve the span and force at least three reads incident to each interior site. The missing cut is the contracted boundary singleton, whose literal witness is:

| First prime | Eleven half-gaps | Apex |
|---:|---|---:|
| 7719401 | 3, 6, 4, 8, 4, 3, 8, 7, 5, 7, 23 | 7 |
| 39341177 | 15, 6, 4, 8, 4, 3, 8, 7, 5, 7, 11 | 1 |

Both have prime span 156 and identical ordered residues mod12. The two lists of actual primes differ by translation 31,621,800 at interior positions, and 31,621,776 at both ends. Thus exactly the edges between the contracted endpoints and the interior give different sums. The apices are 7 and 1. A bank with at most two such edges cannot distinguish the opposite apices under one lie. This forces degree at least three at the contracted boundary vertex too.

Summing the eleven degree requirements yields ceil(33/2)=17. Reads of the free span itself yield no information and cannot help. This includes every possible physical length, regardless of whether the bank reconstructs all heights or only the apex.

## Matching upper bound

In Fermat’s 18-edge bank delete (0,2),(0,4) and add (2,4). The resulting graph has seventeen edges:
```
[[0,3],[1,3],[1,4],[1,5],[2,5],[2,6],[3,7],[4,8],[5,9],[6,9],[6,10],[7,10],[7,11],[8,10],[8,11],[9,11],[4,2]]
```
With 0 and 11 contracted, every nontrivial cut (represented by a nonempty subset of the ten interior sites) has at least three edges. Exactly ten cuts have size three. Thus there are three edge-disjoint paths from the boundary to every interior vertex. For a read starting/ending at site 11, translate its potential using the trusted full span first; this is an exact known constant. Median path sums recover each height despite a single lie in the entire bank. The apex follows. Every physical paid edge has length 2,3,4.

## Replay

```js
const W=[{"p":7719401,"g":[3,6,4,8,4,3,8,7,5,7,23],"a":7},{"p":39341177,"g":[15,6,4,8,4,3,8,7,5,7,11],"a":1}];
function prime(p){if(p<2)return false;for(let q=2;q*q<=p;q++)if(p%q===0)return false;return true;}
function apex(g){while(g.length>1)g=g.slice(1).map((x,i)=>Math.abs(x-g[i]));return g[0];}
const P=W.map(({p,g,a})=>{let A=[p];for(let x of g)A.push(A.at(-1)+2*x);
 for(let j=p;j<=A.at(-1);j++)if(prime(j)!==A.includes(j))throw Error("adjacency");
 if(apex(g)!==a||A.at(-1)-p!==156)throw Error("apex/span");return A;});
if(P[0].some((x,i)=>x%12!==P[1][i]%12))throw Error("residues");
for(let u=0;u<12;u++)for(let v=u+1;v<12;v++)
 if((P[0][v]-P[0][u]!==P[1][v]-P[1][u])!==((u===0||u===11)!==(v===0||v===11)))throw Error("cut");
const E=[[0,3],[1,3],[1,4],[1,5],[2,5],[2,6],[3,7],[4,8],[5,9],[6,9],[6,10],[7,10],[7,11],[8,10],[8,11],[9,11],[4,2]];
let min=Infinity,c=0;
for(let s=1;s<1024;s++){
 let h=x=>x===0||x===11?0:(s>>(x-1))&1;
 let n=E.filter(([u,v])=>h(u)!==h(v)).length;min=Math.min(min,n);c+=n===3;
}
if(min!==3||c!==10||E.length!==17)throw Error("graph");
```

Discovery: sieve odd primes through 80 million, match windows by start residue mod12, first half-gap mod6, sum of first and last half-gaps, and nine intervening half-gaps. Two rolling hashes are used for lookup only; the two full prime intervals and every physical query difference are verified independently. No minimum-height claim.

## Three archive transfers
- [December metagraph contraction ports](https://github.com/eliottcassidy2000/math/blob/fd54a559dd4ee85d43db743d515bfed899dee28e/research/metagraph_spanning_path_fibers_and_contraction_ports_20261213.md): retain the actual incident edges when two sites become a single quotient mark.
- [November prime-24 and hexagon prism](https://github.com/eliottcassidy2000/math/blob/fd54a559dd4ee85d43db743d515bfed899dee28e/05-knowledge/results/prime24_boundary_and_hexagon_prism_20261126/README.md): suggests repairing the boundary by a local two-edge replacement.
- [First-25 square-sum and Beatty degree threshold](https://github.com/eliottcassidy2000/math/blob/fd54a559dd4ee85d43db743d515bfed899dee28e/research/first-25-square-sum-seam-and-beatty-degree-threshold.md): distinguishes fixed boundary behavior from the degree of the internal sites.
