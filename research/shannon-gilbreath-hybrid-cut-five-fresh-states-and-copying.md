# Deletion, copying, fusion and fresh rectangles: exact mixed cost at the 14-port Gilbreath seam

Merge [Fermat's minimum live port basis](https://github.com/eliottcassidy2000/math/blob/753294bb30f9403920e07bcf200b3750b28df3c2/research/fermat-gilbreath-minimum-live-port-basis-at-language-cuts.md), [the conflict graph](https://github.com/eliottcassidy2000/math/blob/bc1b31812d0eb4918cd85ba0a552a70a8e12c914/research/shannon-gilbreath-conflict-graph-exact-semantic-cut-quotient.md), and [Euler's exact Boolean-rank 9 refactor](https://github.com/eliottcassidy2000/math/blob/a6e0b7955b168da9dfdb567e8a985c0913137491/research/gilbreath-cut-boolean-rank-nine-vs-eleven.md).

## Joint theorem

At one trimmed layered NFA cut, let A_i and B_j be its exact prefix and suffix profiles. An old-port block S contributes the rectangle R(S) = {(i,j): A_i meets S and B_j meets S}. Call it safe if S is independent in the conflict graph. If copying old cut states is allowed before fusing, one may choose overlapping safe blocks. Their union must cover the original compatibility matrix M. This is necessary and sufficient: every output rectangle is safe, and cover preserves every admitted word. In this model the minimum count is exactly set cover by rectangles R(S) of **maximal independent sets**. Replacing an independent block by an extending maximal one never loses an accepted word or adds a forbidden one. Disjoint deletion-and-fusion is the restriction that the chosen S are disjoint; arbitrary fresh rectangles need not be R(S) for any S. These are distinct optimization problems.

In a binary matrix of exact profiles, any fresh rectangle may also be extended to a maximal all-ones rectangle. Thus the lexicographic optimization (total width, number of fresh states) is finite: use all maximal-safe-old-block rectangles at cost zero and all maximal 1-rectangles at cost one (duplicates at cost zero), and cover M. Even if an extension of a fresh rectangle becomes an old-port rectangle, this only lowers cost, so completeness of this search is not compromised. This prices cut states, not the adjacent layers needed to reconstruct them.

## An exact 4-state example where copying matters

Take A=[12,6,11], B=[5,8,2] as 4-bit masks (decimal). The admitted board is
```
110
101
111
```
and the conflict graph is the triangle on old vertices 1,2,3 with vertex 0 isolated. The safe maximal blocks are {0,1},{0,2},{0,3}. Two blocks {0,1} and {0,3} cover the full board, attaining its minimum of two (the board is not rectangular). But disjoint deletion and fusion need at least three. The entries in row 1,column 2 and row 2,column 3 (one-based) force ports 3 and 1 respectively. With only those two blocks, the two entries in column 1 of rows 1,2 force port 0 into both of them; port 2 cannot join either due to conflict. Thus overlapping copies are essential. Three disjoint blocks suffice by keeping the original 1,2,3 and adding 0 to any one that covers its extra word (e.g. {0,3}). Direct sums of t independent such compatibility boards give the exact additive contrast 3t versus 2t; no one rectangle can cross separate diagonal boards.

## Exact mixed price at the real wheel seam

Use the 13 prefix and nine suffix profile masks from the cited actual 2,909-wheel row-8 seam. Its conflict graph K14 minus three independent edges has eleven maximal independent blocks. Each of these has a private admitted profile pair that no other maximal block covers. Consequently neither arbitrary deletion nor copying before fusion improves its old-only optimum 11. This is substantially stronger than just chromatic optimality (which did not permit deletion).

Euler gave the unrestricted optimum 9 via a fooling set of size 9. Among **all width-9 replacements**, however, at least **5 are fresh rectangles**, even if arbitrary copying, deletion and fusion are allowed for the other four. Here fresh means not built as a union of safe old ports. An optimal mixed cover, encoded by (row mask, column mask, fresh flag) is
```
128,36,0
289,133,1
4671,1,0
35,104,0
2151,8,0
3127,12,1
4454,256,1
45,17,1
318,3,1
```
The old rectangles use blocks 128,1,8448,16 respectively. The exact lower bound is a tiny exhaustively checked problem: extend all fresh rectangles to maximal ones, and old blocks to maximal safe sets. The resulting distinct candidate list has 35 rectangles. Every 9-cover must assign precisely one rectangle to each of Euler's nine fooling set entries. The counts of candidates at those entries are (4,3,8,3,2,2,2,3,3); their product is only 20,736. The following exact replay checks all candidate choices with safe union pruning. The minimum five is attained as above. One does not assume that the optimum arbitrary Boolean-rank cover is a quotient of the given internal states.

```js
let A=[8309,10519,2583,515,11,3959,2064,128,5124,1,8,20,2049],
 B=[1537,1026,4300,8216,608,8608,288,1088,6144],
 C=[1,2,4,8,16,128,512,2048,96,8448,5120],
 F=[[0,4],[1,6],[2,1],[6,3],[7,5],[8,7],[9,0],[10,2],[12,8]];
let M=A.map(a=>B.reduce((z,b,i)=>z|((a&b)?1<<i:0),0)),
 full=M.reduce((z,c,i)=>z|(BigInt(c)<<BigInt(9*i)),0n),
 fm=F.map(([i,j])=>1n<<BigInt(9*i+j));
for(let k=0;k<9;k++){let [i,j]=F[k];if(!(M[i]>>j&1))throw Error("fool");for(let l=0;l<k;l++){let [r,s]=F[l];if((M[i]>>s&1)&&(M[r]>>j&1))throw Error("fool")}}
function rect(a,b){let r=0n;for(let i=0;i<13;i++)if(a>>i&1)r|=BigInt(b)<<BigInt(9*i);return r}
let old=C.map(s=>{let a=A.reduce((z,x,i)=>z|((x&s)?1<<i:0),0),b=B.reduce((z,x,i)=>z|((x&s)?1<<i:0),0);return {a,b,v:rect(a,b),cost:0,s}});
for(let k=0;k<old.length;k++)if(!(old[k].v&~old.reduce((v,x,i)=>v|(i===k?0n:x.v),0n)))throw Error("not essential");
let R=[...old];for(let b=1;b<512;b++){let a=M.reduce((z,x,i)=>z|((x&b)===b?1<<i:0),0);if(!a)continue;let bb=511;for(let i=0;i<13;i++)if(a>>i&1)bb&=M[i];if(bb!==b)continue;let v=rect(a,b);if(!R.some(x=>x.v===v))R.push({a,b,v,cost:1})}
let arr=fm.map(f=>R.filter(x=>x.v&f)),order=[...arr.keys()].sort((a,b)=>arr[a].length-arr[b].length);
let best=10,wit=null,vis=0,suffix=Array(10).fill(0n);
for(let t=8;t>=0;t--)suffix[t]=suffix[t+1]|arr[order[t]].reduce((m,x)=>m|x.v,0n);
function dfs(t,c,v,p){vis++;if(c>=best||(v|suffix[t])!==full)return;if(t===9){if(v===full){best=c;wit=p.slice()}return}for(let x of arr[order[t]].sort((a,b)=>a.cost-b.cost))dfs(t+1,c+x.cost,v|x.v,[...p,x])}
dfs(0,0,0n,[]);
if(best!==5||R.length!==35)throw Error("price");
console.log({best,wit:wit.map(({a,b,cost,s})=>[a,b,cost,s]),vis});
```
Observed 2580 visited nodes including pruning. This proves the exact mixed price on the given local finite wheel seam, not a smaller global wheel cutoff.

## Archive connections
* The [Mondrian pinwheel cut](https://github.com/eliottcassidy2000/math/blob/76f84be29abb46cdf6038f41b1686037aceb4bd2/research/hardy-gilbreath-language-rectangle-gram-cut-and-mondrian-pinwheel.md) motivates overlaps vs disjoint tilings; the exact category here depends on old ports, not just the outer square.
* The [graceful tree completion obstruction](https://github.com/eliottcassidy2000/math/blob/56b46fc0ddc499d6d88df177089e91c8d88ca0d8/05-knowledge/results/graceful_fiber_obstructions_20261019.md) similarly prices shared colors, not unmarked size.
* The [tetrahedral projective repairs](https://github.com/eliottcassidy2000/math/blob/a36a4700bc2e54371448179ecd726b44f93f90e3/05-knowledge/results/fermat_tetrahedral_pair_repairs_projective_weighting_20261211.md) motivate distinguishing actual permitted repairs from fresh rational witnesses; here the distinction is quantified by five new rectangles.
