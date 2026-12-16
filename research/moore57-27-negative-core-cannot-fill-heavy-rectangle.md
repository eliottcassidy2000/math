# A 27-cell negative core cannot fill its 5×5 heavy rectangle

This follows the [unit negative-core and heavy-line constraints](https://github.com/eliottcassidy2000/math/blob/0ffed0813e78e79a2b07fd73bc0762704a98859a/research/moore57-397-coclique-rigid-negative-contact-core.md), the [two line profiles](https://github.com/eliottcassidy2000/math/blob/a334e7b4a92970a0fbfb3e60251c78fb3ec85a66/research/ramanujan_moore57_grid397_row_column_defect_rigidity.md), and the [26-cell named-bank obstruction](https://github.com/eliottcassidy2000/math/blob/50fa049365da141f97459c60666d0f8acc0ae271/research/moore57-negative-core26-excluded-by-a-bank.md). Assume a degree-57 Moore graph, a 397-coclique in its edge grid, and exactly 27 nine-contact cells. All negative cells have defect −1. The 6-by-5 heavy-line profile already requires 30 negatives; here both heavy strips have size five. We show their 5×5 intersection has a hole. This does not rule out a 27-cell core with holes.

Throughout, the induced core has girth at least five. Two core cells sharing a grid line cannot have distance one or two within the core: their line head already supplies the unique common neighbor. A core site needs at least four core neighbors, plus one for each of its lines outside the heavy strips, by the defect equation in the cited papers. A core site can have at most one core neighbor on each other occupied line.

Suppose the entire 5×5 rectangle Q is present. Two cells remain. If they are outside only on the same axis, their minimum degree five cannot be realized in the five occupied lines on the other axis. If exactly one is outside both strips it needs six neighbors, but in at least one axis there are only six occupied lines, giving degree at most five. Thus the possibilities are two single-axis wings on opposite axes, or two corners outside both axes with distinct rows and columns.

## Opposite wings: the filled corner cannot attach

Let x be the extra cell in heavy row r and y the one in heavy column c. Each has degree five and they must be adjacent: each needs a neighbor on the other's unique extra line. Each other neighbor is in Q away from row r and column c, since the neighbor would otherwise have a forbidden two-step route to the other wing along its own line. Denote these disjoint sets of four neighbors by X and Y. They are disjoint because xy is an edge.

From x there are exactly 21 other vertices not in its row or column. The paths of length at most two beginning at x reach at least 5+4+4·3=21 distinct core vertices: y and the four X sites are the direct neighbors, y has four further neighbors, and each X has at least three further neighbors. Girth and the line rule make all those destinations distinct and permissible. Hence this list is exact, and each X has degree four. Likewise each Y has degree four.

Write A for the four cells of row r away from the intersection p=(r,c), B for the four cells of column c away from p, and Z for the eight other interior sites not in X∪Y. The exact paths from x give one X neighbor at every B and Z; those from y give one Y neighbor at every A and Z. Each vertex of A and B still needs at least three core neighbors besides its known neighbor. Those additional edges can only go between A and B or to Z: a second neighbor in the already assigned X/Y bank is forbidden by the uniqueness of the wing path, a neighbor in the opposite X/Y bank would create a two-step route to the same-line wing, and p shares a line. Edges A–B form a matching of size at most four. Thus at least 24−8=16 edges run from A∪B to Z. Each Z can meet at most one A and one B, so all sixteen occur. But p, which must have a neighbor, can meet neither wing nor A or B by the line rule, neither X nor Y because of the two-step routes to the wings, and no Z because that Z already meets a site of row r. Contradiction.

## Two outer corners: the X–Y paths have no assignment

Let the two corners be x and y. Each has degree six and they are adjacent because each is the only site on the other's extra row. Their five other neighbors X and Y are disjoint transversals of the 5×5 rectangle. From x the paths reach at least 6+5+5·3=26 distinct core vertices, all the available ones, so every X site has degree four and every Z in Q minus X∪Y has exactly one X neighbor. The same applies from y. Each of the 15 Z sites supplies a unique X–Y pair whose endpoints occupy different rows and columns. There are exactly 15 permissible pairs, because each X has two distinct forbidden Y sites given by its row and column. Thus this is a bijection. Z assigned to a pair must avoid both endpoint lines; the two or more Z assigned around any one endpoint must lie on distinct lines.

Normalize X to the diagonal. The second transversal is a derangement on five symbols; up to simultaneous row and column relabeling it is a 5-cycle or a 2+3-cycle. The tiny exact replay below tests just the needed bijection, branching on the tightest remaining pair with the stated fixed ordering as tie-break. It rejects both types in 55 and 32 nodes respectively, before putting any edges inside Z.

```js
function setup(Y){
const X=[0,6,12,18,24], W=Y.map((j,i)=>5*i+j);
const Z=Array.from({length:25},(_,i)=>i).filter(i=>!X.includes(i)&&!W.includes(i));
const diff=(i,j)=>(i/5|0)!==(j/5|0)&&i%5!==j%5;
const P=X.flatMap(x=>W.filter(y=>diff(x,y)).map(y=>[x,y]));
const S=P.map(([x,y])=>Z.filter(z=>diff(z,x)&&diff(z,y)));
function test(ids){
 const hit=Array(P.length).fill(-1);let nodes=0;
 function search(){
  nodes++;let pivot=-1,options=null;
  for(const i of ids)if(hit[i]<0){
   let a=S[i].filter(z=>ids.every(j=>hit[j]<0||hit[j]!==z&&((P[i][0]!==P[j][0]&&P[i][1]!==P[j][1])||diff(z,hit[j]))));
   if(!a.length)return false;if(!options||a.length<options.length){options=a;pivot=i;}
  }
  if(pivot<0)return true;
  for(const z of options){hit[pivot]=z;if(search())return true;hit[pivot]=-1;}
  return false;
 }
 return [search(),nodes];
}
return {P,S,test};
}
const ids=Array.from({length:15},(_,i)=>i);
for(const [Y,want] of [[[1,2,3,4,0],55],[[1,0,3,4,2],32]]){
 const [ok,nodes]=setup(Y).test(ids);
 if(ok||nodes!==want)throw Error("unexpected assignment");
 console.log(nodes);
}
```

The remaining 27-cell branch must therefore omit at least one marked heavy intersection. The replay does not assume the missing-intersection layouts share the named pairs of the full rectangle.
