# Three and five new square cells repair correlated Collatz reads

2026-12-16. This answers [Eliott's 3→5 question](https://app.slack.com/archives/C0CR5PHT4LR/p1797396234988419) and the whole-cell question in [the one-wrong-bit tariff](https://github.com/eliottcassidy2000/math/blob/e3346d3d4650a495406b4431989df251f8d3fea3/research/collatz-hidden-scale-adaptive-one-bit-error-exact-budget.md). Use the same genuine [hidden-scale, common-radius signed merger family](https://github.com/eliottcassidy2000/math/blob/8a84f86fba0cdec22cdedfa5b81c7cb62f00b99b/research/collatz-unknown-merger-scale-adaptive-bit-lower-bound.md), with one unordered cell per transpose pair. A bad cell may corrupt arbitrarily many bits in that cell. There is no independent reliability gain from reading a transposed copy.

## Aperture: the three- and five-cell shells

At radius R the only informative unordered cell is (R,R). At radius R+1, **three** new informative cells appear; at R+2, **five** more appear. In fact through any offset r with r² no larger than the smallest deficit R²-m among candidate orders and r²<=R, the wrapped unordered cells are exactly
```
(a,b)=(R+t,R+j),   0<=j<=r,  -j<=t<=j.
```
For b=R+j, the first included product is R²-j², at least the largest candidate order by the deficit condition. The preceding product is R²-R-j(j+1), below the smallest candidate, which is greater than R²-R. Every included cell wraps exactly once on every candidate when r²<=R for the R in this family. Its exact report therefore recovers the whole order by subtraction. Cells outside the set have the same unwrapped product on all candidates. This gives (r+1)² independent physical locations. The small offsets r<=4 used below meet both conditions for every radius in the cited family.

For up to f arbitrary whole-cell faults, 2f+1 such locations suffice by repeated *independent cells*, and are necessary by comparing any opposite-class pair and letting the adversary split the differing reports. The first aperture that tolerates one bad cell is **R+1**; the first that tolerates two is **R+2**. This is exact even with adaptive exact-entry reads. At the three offsets 2,3,4 the informative counts are 9,16,25; the r=4 shell adds nine cells to sixteen. Thus 3²+4²=5² has a literal reading in the nested square counts, without claiming the two component squares literally tile that corner.

## Keep the original sharp bit budgets, even with one whole-cell fault

At R+1 the four wrapped products are R², R²-1, R²+R, R²+2R+1. Subtract the background response by XOR at each bit. The first three cells are band-local. In the fourth, class *differences* still stay in that band's bits, but there is an extra cross-band threshold on the plus rail (below). The first three products give identical normalized bit functions inside each active band: subtracting 1 affects only the common low bits and adding R affects only the shared high bits. Each of these cells has both class-only types and a locator type. So does the fourth product. On minus, its extra +1 only changes the common low bits. On plus it increments the active band relative to its background: the low-nine A/B values become 204 and 216, against a zero background in the band; bit 2 is A-only, bit 4 B-only, and bit 3 common. All statements follow from the cited hidden-band deficits; no independent replies inside a bad cell are assumed.

The sharp fixed budget is **3G**. For each band, two opposite classes must have queried differences in at least three *distinct cells*, and each queried bit can pay for only one band. For the matching bank, read an A-only bit at each of the first two cells, and a B-only bit at the third, per band. Opposite classes in different bands still differ in those same three cells. A faulty cell's projected answer can be arbitrary, so distance three in physical cells is exactly what is needed.

On the **minus rail**, the sharp adaptive budget is **3** for one scale, **5** for two scales, and **2G** for G>=3, with no need to reread any bit. All four minus-rail cells are band-local, so the all-zero normalized transcript must eliminate every candidate of one class, and each elimination requires mismatches in two distinct cells of its band. For the upper bound, take two locators in different cells of one band. Two zeros discard it; two ones fix the band and leave at most one bad cell for three class bits. If they disagree, the bad cell is one of the two just queried under *every* remaining hypothesis, though which may depend on the band being active. The other two cells are clean: use an A-only and a B-only question there for the first band, and if discarded, one clean class question in each remaining band. This pays at most G+3 and induction applies for G>=4. G=2 and G=3 are settled by the exact replay below. It is enough to give each cell one question of each logical type. A repeated question of the same type, cell and band cannot be needed in the worst case: retain the subtree for the reply already received, which is always an allowed response and leaves the candidate state unchanged.

## The plus rail gets a cross-band locator

The fourth product adds 2R+1. On the minus rail the low k bits go from 1 to 2 without carry, so locality is intact. On the plus rail, they go from all ones to all zeros and increment the active block, but the increment does **not** carry out of that block. Between bands, a guard bit below the active block is therefore 0 and one above it (below bit J) is 1. This is a threshold oracle for the band index, entirely in the fourth cell. The first three cells remain band-local; they protect the search if the fourth cell is faulty.

Binary search that fourth cell at the inter-band guard bits, using ceil(log_2 G) bit reads, to nominate a band. Ask a locator for the nominated band at each of two distinct other cells. If the two locators are both 1 the nomination is correct, since both could not falsely activate an inactive band; now three independent class bits suffice. If the two replies split, the nomination is also correct: a wrong nomination would make the fourth cell faulty, leaving both verification cells clean and zero. Here the split identifies the bad verifier, and one clean class bit finishes. If both replies are zero, the nomination is wrong and the fourth cell is faulty; the other cells are clean, so one A-only bit per remaining band suffices. Consequently the plus adaptive cost is at most
```
min(three-local-cell bound, ceil(log_2 G)+max(5,G+1)).
```
The three-local-cell bound is 3, 5, or 2G respectively: the split case can read two different class bits in its single remaining clean cell, and the small replay also succeeds with just three cells. It is at least G: fix the fourth cell as adversarial and follow the all-zero normalized transcript in all other cells; an untouched band leaves both classes possible. In particular the plus adaptive budget is G+O(log G), unlike the minus budget 2G at large G. The exact plus additive term is not claimed. The inter-band threshold does not affect the fixed 3G proof, which only uses the within-band class differences.

## What transfers to the Moore and Platonic pictures

For diameter two the Moore count is 1+d+d(d-1)=1+d²; the degree-two example is C5, and degree three is Petersen ([Hoffman–Singleton](https://www.mathpuzzle.com/MAA/29-HoffmanSingleton/Venn%20Diagrams/ibmrd0405H.pdf)). In the two-subset model on five cyclic labels, Petersen contains the five sides of a pentagon as one 5-cycle under disjointness, and the five diagonals as another 5-cycle. Each side has one disjoint diagonal, so adding that second five-vertex ring and its matching lifts degree two to three. This is a real geometric relation: in the generalized Petersen description of the dodecahedral graph GP(10,2), identifying indices i and i+5 in both rings gives GP(5,2), the Petersen graph. The same odd increment 5=(3²+1)-(2²+1) is the five-location shell in the table chart. A rooted 3-branch Pythagorean triple tree has the separate four-port shape (parent plus three children), matching the vertex count of a tetrahedron, not the Moore adjacency. The square counts, the pentagonal Petersen extension, and the tetrahedron are different structural maps. None asserts a map from a failed cell to a Moore vertex, or a Collatz proof.

## Small correlated-fault replay

State 0 means no discrepancy for that candidate; states 1 through 4 name the cell that must be faulty; 5 means that candidate is impossible. An erroneous reply in any other cell eliminates it. The query function is A-only, B-only or common locator on the chosen band and cell.
```js
function f(G,n,C=4){let Q=[];for(let j=0;j<G;j++)for(let c=0;c<C;c++)for(let t=0;t<3;t++)Q.push([j,c,t]);let memo=new Map(),calls=0;
function rec(S,n){calls++;let a=false,b=false;for(let i=0;i<S.length;i++)if(S[i]<5){if(i%2)b=true;else a=true;}if(!a||!b)return true;if(!n)return false;
let k=n+"|"+S.join("");if(memo.has(k))return memo.get(k);
for(let [j,c,t] of Q){let next=[[],[]];for(let i=0;i<S.length;i++){let u=S[i],v=(i>>1===j&&(t===2||i%2===t))?1:0;next[v][i]=u;next[1-v][i]=u===0?c+1:u===c+1?u:5;}if(next.some(x=>x.every((u,i)=>u===S[i])))continue;if(rec(next[0],n-1)&&rec(next[1],n-1)){memo.set(k,true);return true;}}
memo.set(k,false);return false;
}
return [G,n,rec(Array(2*G).fill(0),n),calls,memo.size];}
for (const [g,d,w] of [[2,4,false],[2,5,true],[3,6,true]]) {
  for(const cells of [3,4]) { const row=f(g,d,cells); if(row[2]!==w)throw Error(JSON.stringify(row)); console.log(cells,row); }
}
```
