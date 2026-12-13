# Two-row seam edits: exact pathwidth, treewidth, and book size

Put s=q/8. At each of the [fourth, fifth, and sixth additive-seam costs](https://github.com/eliottcassidy2000/math/blob/5d024b34ce972506c82f2de86ae214a1c7870d04/research/additive_seam_fifth_sixth_cost_two_edit_spectrum_20261213.md) for q≥131,072, the bad-pair graph is obtained by two cheap edits of eight parallel s-cliques. A cheap edit has a nonzero restriction to the common fiber direction K. The **pathwidth is always s+1**. The **treewidth is either s−1 or s**, even at a fixed cost. The maximum book can range from s−1 up to 4s−2.

Let x,y be the edited rows, with covectors α,β; let a=α(x+y), b=β(x+y). Let “same restriction” mean α|K=β|K, which is stronger than merely being two cheap edits. The treewidth is given by:

| Cost level | Condition for treewidth s (otherwise s−1) |
| --- | --- |
| 4 or 6 | Same restriction |
| 5 | Same restriction but α≠β |

The maximum book is the maximum number of common neighbors of the endpoints of a bad edge; it is not a count of every triangle.

| Level and case | Maximum book |
| --- | ---: |
| 4, α=β | s−1 |
| 4, α≠β | s |
| 5, different home fibers and a≠b | 2s−1 |
| 5, same home fiber and a=b=0, α=β | 4s−2 |
| 5, same home fiber and a=b=0, α≠β | 2s−2 |
| All other level-5 cases | s |
| 6, α=β | s−1 |
| 6, α≠β | 2s |

## Pathwidth: all cheap apices must occupy an interior full-clique bag

This extends the [one-apex treewidth/pathwidth rule](https://github.com/eliottcassidy2000/math/blob/db08eae0b46a5e73baf74f34a290b83d1a1ebc6d/research/seam-widths-from-one-apex-over-cliques.md). A useful general statement is the following. Suppose deleting k apices leaves disjoint cliques of size at most s, including at least three full s-cliques. If every apex has at least k neighbors in every full clique, the pathwidth is exactly s+k−1. This applies to any k cheap seam edits leaving at least three unedited fibers, provided s/2≥k; in particular it applies to every placement of k≤5 cheap edits at large rank.

The upper bound places all apices in every bag in the one-bag-per-clique path. For a smaller pathwidth, every bag would have at most s+k−1 vertices. Choose one full bag for each full clique and order these bags along the path; there cannot be two at the same position when k≤s. For an apex, no two such bags can be strictly before its interval: all of its at least k neighbors in the earlier clique must persist through the later bag, choking its k−1 free slots. The same argument applies after the apex interval. Consequently every *interior* full-clique bag must contain *every* apex, an impossibility at the smaller width. For the two edits there are at least six full cliques, and every apex sees s/2 vertices in each. Thus their pathwidth is s+1, whatever the shared edge does.

## Treewidth: complementary halves make a larger minor

An unedited fiber clique is called complementary when the two apex neighborhoods there are complementary half-cliques. It exists exactly in the treewidth-s cases in the table. To see this, if the restrictions differ, they are independent over F₂, so the apex neighborhoods overlap in a quarter of every unedited fiber. If the restrictions agree, δ=α+β is a functional on the three-bit quotient. At a vertex z of an unedited fiber their adjacency flags differ by
```
δ(z+x) + b
```
over F₂; the home-fiber indicators vanish there. If δ≠0, the nonconstant affine bit takes both values among the six or seven unedited fibers, so some full clique is complementary and some full clique has identical neighborhoods. If δ=0, all unedited fibers are complementary exactly when a=b=1, which occurs at levels 4 and 6, not 5.

A complementary full clique together with a contraction of the two apices gives a clique minor of order s+1. When the apices are not adjacent, join them by a path through a different unedited fiber (each has a neighbor in it), and contract that path. This proves treewidth at least s. Without a complementary clique the lower bound s−1 comes from an ordinary full clique.

For the upper bound, add the apex edge for free in a supergraph and eliminate each remaining clique with both apices present. First eliminate its vertices with no apex neighbor; those have degree at most s−1. Let u be the number of vertices then left in that clique, i.e. the size of the union of the two apex neighborhoods. If there is a vertex with just one apex neighbor, eliminate one such vertex first at degree u; every later elimination in that clique has degree at most u even with fill. If every remaining vertex has both apex neighbors, its first degree is u+1, but in this case u≤s/2. On a noncomplementary full clique u≤3s/4, and on a shortened clique u≤s−1. A complementary full clique admits degree s. These bounds complete the treewidth classification.

## Books and the two earlier Erdős dictionaries

For any internal edge of an unedited s-clique the book is s−2 plus the number of apices seeing both endpoints. If some unedited clique has a common apex-neighborhood of size at least two, the maximum over internal edges is exactly s. If all unedited cliques are complementary it is s−1; the shortened cliques cannot exceed s−1, even with both apices. Edges between an apex and a nonapex have at most s/2 pages.

The only larger book can come from the edge xy itself. Before deleting the two centers, the common neighborhood contributes s/4 per fiber for distinct restrictions. For equal restrictions it contributes s/2 in each fiber where the flags coincide and zero on complementary fibers. The two home-fiber indicators flip the comparison at precisely the two home fibers if they are different, and cancel if the homes agree. Write e=1 if the homes agree and e=0 otherwise. The two spurious contributions at the centers are (e XOR a)+(e XOR b). Thus at level 5 with different homes and one toggle, either distinct restrictions or exactly four coincident fibers give 2s−1 pages. At level 5 with the same home and no toggles, all eight fibers coincide for equal covectors and otherwise the pre-deletion count is 2s; subtract 2. At level 6 the edge is present without any center contributions: there are zero common neighbors for equal covectors and 2s otherwise. These are all ways the apex edge can contribute. At least one equal or quarter-overlap full clique supplies the value s in the remaining cases.

In the archived [Erdős #151 two-copy hub hosts](https://github.com/eliottcassidy2000/math/blob/678bdc0a91904353a713e77ba0b452b87edd8f41/05-knowledge/results/fermat_erdos151_hub_scratch_rounding_and_exact_unrestricted_pathwidth_20261212.md), the peak red count is q+1+pathwidth. Thus all three new levels give q+s+2, while even the same fifth cost can hide a maximum book of s, 2s−2, 2s−1, or 4s−2. This makes a concrete negative control for the [Erdős #600/#1033 book ledger](https://github.com/eliottcassidy2000/math/blob/678bdc0a91904353a713e77ba0b452b87edd8f41/05-knowledge/results/euler_erdos_1033_600_marked_book_ledger_matching_20261212.md): the host pathwidth observer does not recover the local page obstruction. Neither transfer decides the underlying open problems.

## Replay

The subset dynamic programs use vertex-separation for pathwidth and elimination with fill for treewidth on small two-apex scaffolds. The book table is tested exhaustively on the two address types at 64 rows as a shape check, not as an assertion about the numerical cost ordering at that rank.

```js

const pc=x=>{let n=0;while(x){x&=x-1;n++}return n};
function widths(A){
 const n=A.length,lim=1<<n,pw=new Uint8Array(lim),tw=new Uint8Array(lim).fill(n);
 tw[0]=0;
 for(let S=1;S<lim;S++){
  let b=0,prev=n;
  for(let Y=S;Y;Y&=Y-1){const u=Y&-Y,i=31-Math.clz32(u);prev=Math.min(prev,pw[S^u]);b+=!!(A[i]&~S);}
  pw[S]=Math.max(b,prev);
 }
 for(let S=0;S<lim-1;S++)for(let Y=(lim-1)^S;Y;Y&=Y-1){
  const u=Y&-Y,i=31-Math.clz32(u);let reach=A[i],todo=reach&S,done=0;
  while(todo){const b=todo&-todo;done|=b;reach|=A[31-Math.clz32(b)];todo=(reach&S)&~done;}
  const D=pc((reach&~S)&~u);tw[S|u]=Math.min(tw[S|u],Math.max(D,tw[S]));
 }
 return [tw[lim-1],pw[lim-1]];
}
function three(pattern,edge){
 const G=Array(14).fill(0);function add(x,y){G[x]|=1<<y;G[y]|=1<<x}
 if(edge)add(0,1);
 for(let i=0;i<3;i++)for(let j=0;j<4;j++){
  const x=2+4*i+j;for(let k=0;k<j;k++)add(x,2+4*i+k);
  if((3>>j)&1)add(x,0);if((pattern[i]>>j)&1)add(x,1);
 }
 return G;
}
const checks=[[3,3,3],[12,3,3],[5,5,5],[12,12,12]].flatMap((p,i)=>[false,true].map(edge=>[widths(three(p,edge)),[i%2?4:3,5]]));
if(checks.some(([a,b])=>a.join()!==b.join()))throw Error(JSON.stringify(checks));

const s=8,q=64,mask=s-1;
let seen=new Set();
for(const y of [1,8])for(let a=1;a<q;a++)for(let b=1;b<q;b++){
 if(!(a&mask)||!(b&mask))continue;
 const x=0,d=y,old=+(y<s),A=pc(a&d)%2,B=pc(b&d)%2;
 const edit=!(A&&B)?5:old?6:4;
 const relation=a===b?0:(a&mask)===(b&mask)?1:2;
 const E=Array(q).fill(0n),edge=(i,j)=>!!((E[i]>>BigInt(j))&1n);
 for(let i=0;i<q;i++)for(let j=0;j<i;j++)if(Number((i&~mask)===(j&~mask))^(i===x||j===x?pc(a&(i^j))%2:0)^(i===y||j===y?pc(b&(i^j))%2:0)){
  E[i]|=1n<<BigInt(j);E[j]|=1n<<BigInt(i);
 }
 let book=0;
 for(let i=0;i<q;i++)for(let j=0;j<i;j++)if(edge(i,j)){
  let v=E[i]&E[j],n=0;while(v){v&=v-1n;n++;}book=Math.max(book,n);
 }
 let want=s;
 if(edit===4&&relation===0)want=s-1;
 if(edit===5&&A!==B&&old===0)want=2*s-1;
 if(edit===5&&A===0&&B===0&&old===1)want=relation===0?4*s-2:2*s-2;
 if(edit===6)want=relation===0?s-1:2*s;
 if(book!==want)throw Error([y,a,b,book,want]);
 seen.add([edit,old,A+B,relation].join(":"));
}
console.log({widthExamples:checks.length,bookCases:seen.size});

```
