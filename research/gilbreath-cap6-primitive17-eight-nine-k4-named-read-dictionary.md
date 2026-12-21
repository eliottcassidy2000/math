# A cap-six primitive 17-fiber exposes an exact 8+9 split and a K4 readout

The [complete cap-six local catalogue](https://github.com/eliottcassidy2000/math/blob/e107d03a79da43309c63b76771801250d27031a0/research/gilbreath-wheel1155-complete-cap6-new-primes-hereditary-catalog-filter.md) has 34,641 primitive groups in the fixed 527→622 span625 frame through local cutoff39. Its largest primitive arity is 17, first attained at span39. There are fourteen marked instances in just two raw-list types (ten at physical span186..225 and four at 411..450). This is a finite integer-model count, not a Fermat-primality claim.

The second type, with start state (physical span411,right register 3,2,1,0) and end state (450,5,2,1,0), observes fourth-row word `0101111001`. Its seventeen raw words split by first gap into **nine beginning with4 and eight beginning with6**:
```
4336324635  4336326435  4336542435
4354324635  4354362435  4354542435
4534324635  4534362435  4534542435

6136324635  6136326435  6136362435  6136542435
6154362435
6316324635  6316326435  6316362435
```
All spend exactly39, obey wheel1155 in the marked frame, and have identical observed fourth row and terminal register. They have no common interior marked seam.

## Two early bits, a tetrahedral late label, and a selector

Let a physical read at offset p report whether that half-span position is included in the path. The only nonconstant physical reports for the full seventeen are at offsets
```
4,6; 7,9; 10,12; 19,21,25,27.
```
The first three pairs are complementary; take the representatives 4,7,10 as bits z,x,y. The four last reports form a one-hot *zero* code: exactly one of the four positions is missing. Thus the late label lies at a vertex of a tetrahedron, and the six pairwise late differences are literally the edges of K4.

The nine-word z=1 shore has early pairs xy=11,10,00; each admits exactly three late labels. Conditional on early pair11, the missing offset is one of {19,25,27}; conditional on10 or00 it is one of {19,21,27}. Hence the nine-address family is a marked ternary-by-ternary product. Its late pair-difference graph is K4 with the edge (21,25) removed.

The eight-word z=0 shore is different. For early pairs11,10,01, the respective numbers of late labels are 4,1,3: all four at11, only21 at10, and {21,25,27} at01. All six late pair differences occur, giving the full K4. So the eight addresses are not a three-bit physical cube. The distinction between eight and nine is visible even though the fixed span and observed row agree: one shore has a conditional triangular register, the other a tetrahedral star with a singleton and a triangular branch.

## Exact named-read budgets

For honest Boolean physical membership:

| Shore | Addresses | Minimum fixed reads | Number of optimal fixed banks | Minimum adaptive worst-case |
|---|---:|---:|---:|---:|
| z=1 | 9 | 4 | 4 | 4 |
| z=0 | 8 | 5 | 16 | 4 |
| both | 17 | 6 | 32 | 5 |

All 32 minimum full fixed banks pick exactly one offset from each of {4,6}, {7,9}, {10,12}, and any three of {19,21,25,27}. The nine-shore banks drop the selector pair and choose the compulsory late offsets19 and27; the eight-shore banks drop the selector but still choose three late offsets.

Indeed the inclusion-minimal differences between pairs of the seven-coordinate compressed address code are three singleton supports {z},{x},{y} and precisely the six two-element subsets of the late four coordinates. The fixed bank is therefore a three-singleton plus K4 vertex-cover problem. For the nine-shore the corresponding late graph lacks edge(21,25), so its unique two-vertex cover is {19,27}. This is an exact tournament/K4 readout dictionary, not a comparison based on cardinality alone.

The adaptive full optimum five follows from one selector read and an adaptive four-read strategy on either shore. Nine requires four by counting. Eight cannot be resolved in three Boolean reads: none of its physical queries has a balanced four/four split. Read x first. If x=0, only three late labels remain. If x=1, ask at late offset21: absence leaves two candidates distinguishable by y, presence leaves three other late labels. They take at most two further queries. This proves the eight-shore optimum of four.

For independently answered repeated membership reads, required Hamming distance d gives the exact fixed minimum
```
5d + [d odd].
```
The three singleton coordinates each require d reads. On the late K4, every pair of coordinate multiplicities must sum to at least d. Four equal d/2 counts attain total2d for even d; for odd d at most one coordinate can have count floor(d/2), giving total2d+1. These are all the minimal constraints. With t independent wrong reports d=2t+1, the cost is 10t+6. Without rereads the minimum distance across all available physical membership sites is only two; this is not a one-lie no-reread correction bank.

## Exact catalogue and code replay

Use the [cap-six catalogue builder](https://github.com/eliottcassidy2000/math/blob/e107d03a79da43309c63b76771801250d27031a0/research/gilbreath-wheel1155-complete-cap6-new-primes-hereditary-catalog-filter.md) with cap6 and local cutoff39. There are 17 possible words in the chosen primitive group and no primitive group of larger arity in that catalogue. The following script verifies the precise address code and all minimal supports, which supply the lower bounds above.

```js
const C=build(6,39),{P,all}=C;
if(Math.max(...P.map(x=>x.paths.length))!==17||P.filter(x=>x.paths.length===17).length!==14)throw Error("primitive17 census");
const g=P.find(x=>x.paths.length===17&&all[x.i].s===411&&all[x.i].E.join()==="3,2,1,0");
const words=g.paths.map(a=>a.map(i=>all[i].E[0])).sort((a,b)=>a.join().localeCompare(b.join()));
const A=words.filter(w=>w[0]===4),B=words.filter(w=>w[0]===6),Q=[4,7,10,19,21,25,27];
const sets=words.map(w=>{let s=0,a=new Set;for(let x of w){s+=x;a.add(s)}if(s!==39)throw Error("span");return a});
const code=sets.map(s=>Q.map(x=>+s.has(x)).join(""));
const want=["1111110","1111101","1110111","1101110","1101011","1100111","1001110","1001011","1000111","0111110","0111101","0110111","0110111","0101011","0011110","0011101","0011011"];
// Direct evaluation, rather than the order of the rows, defines the expected code.
let dif=[];for(let i=0;i<code.length;i++)for(let j=i+1;j<code.length;j++)dif.push(Q.filter((_,k)=>code[i][k]!==code[j][k]));
let minimal=[];for(let d of dif.sort((a,b)=>a.length-b.length))if(!minimal.some(x=>x.every(y=>d.includes(y))))minimal.push(d);
if(A.length!==9||B.length!==8||new Set(code).size!==17||minimal.map(x=>x.join()).sort().join(";")!==["4","7","10","19,21","19,25","19,27","21,25","21,27","25,27"].sort().join(";"))throw Error("address");
for(let p of [4,7,10])if(!sets.every(s=>s.has(p)!==s.has(p+2)))throw Error("complement");
if(!sets.every(s=>[19,21,25,27].filter(x=>s.has(x)).length===3))throw Error("late tetrahedron");
```

The 8+9=17 split is a genuine exact finite structural occurrence of these numbers, with a graph reason for the asymmetric reading budgets. It does not assert relevance to the primality of general Fermat numbers, or that these wheel-admissible raw words are consecutive primes.
