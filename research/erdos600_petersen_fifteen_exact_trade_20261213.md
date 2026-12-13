# Exact local edit budget for the saturated Petersen fifteen

**Atlas route.** The [#600 repair matching](erdos600_low_codegree_repair_matching_20261213.md) needs low-codegree ports. [Guarded allocation](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/guarded-ternary-allocation/README.md) suggests paying a deletion before reading these ports. [Ramanujan's Petersen completion](https://github.com/eliottcassidy2000/math/blob/c0ba62490742b48a665217b8a39834ff1373f73e/research/ramanujan_petersen_determinant_covers_and_book_saturated_fibers_20261213.md) has none initially and asks for the cheapest profitable trade.

**Exact finite answer.** The 45-edge host admits no changed legal cap-two orientation-free graph after deleting exactly one or two old edges, with any number of insertions. With exactly three deletions, at most six new edges can be inserted, and six are attainable. Thus the minimum deletion budget for any improvement is three, and the minimum total edit count for an improvement is seven: retain the three deletions of the witness and choose four suitable insertions, as below. No claim of optimality among all 15-vertex hosts.

Use the Kneser marking: list the two-element subsets of {0,…,5} in lexicographic order, indexed 0 through 14, and join disjoint pairs. In Ramanujan's vector listing the isomorphism to these indexes is [0,9,14,10,2,8,13,1,7,12,5,4,11,6,3]; comparing all 105 pairs verifies it. In this marking the two-subset union explains codegrees one and three directly. The S₆ relabeling action is edge-transitive, so we may fix the first removed edge before checking any choices of the other deletions.

A six-insertion witness deletes the triangle edges (0,9), (0,14), (9,14). Add (0,1), (0,2), (3,14), (7,14), (9,10), (9,11). Deleting the whole triangle, rather than just a side, means no surviving original edge loses its unique page. Each added edge has a common neighbor already among the post-deletion edges, so **any four** of these six insertions are legal and give a one-edge gain. The full witness gives 48 edges.

**Exhaustive certificate.** For a fixed deletion set the candidate list contains precisely those old nonedges with at most two remaining common neighbors. Every post-deletion old edge or inserted edge must have at most two pages throughout the insertion search, since adding edges only raises codegree. A zero-page edge may acquire its first triangle later, so the lower bound is checked at candidate endpoints of the search, not used to prune partial states. The three searches use 1, 44 and 946 deletion sets, respectively. Here the answer −1 means no legal final graph for that exact deletion count, not just no positive gain.

```js
const P=[];for(let a=0;a<6;a++)for(let b=a+1;b<6;b++)P.push((1<<a)|(1<<b));
const E=[],N=[],G=new Int32Array(15);
for(let a=0;a<15;a++)for(let b=a+1;b<15;b++){
 if(P[a]&P[b])N.push([a,b]);else{E.push([a,b]);G[a]|=1<<b;G[b]|=1<<a;}
}
const pc=x=>{let n=0;while(x){x&=x-1;n++;}return n;};
const c=(g,a,b)=>pc(g[a]&g[b]), toggle=(g,a,b)=>{g[a]^=1<<b;g[b]^=1<<a;};
function scan(k){
 let best=-1,witness=null, cases=0;
 function deletions(i,D){
  if(D.length<k){for(let j=i;j<E.length;j++)deletions(j+1,[...D,E[j]]);return;}
  cases++;
  const g=G.slice();
  for(const e of D)toggle(g,...e);
  const old=E.filter(([a,b])=>g[a]>>b&1), candidates=N.filter(e=>c(g,...e)<=2);
  function insert(i,A){
   if(A.length>best&&old.concat(A).every(e=>c(g,...e)>=1)){best=A.length;witness=[D,A];}
   for(let j=i;j<candidates.length&&A.length+candidates.length-j>best;j++){
    const e=candidates[j];toggle(g,...e);
    if(old.concat(A,[e]).every(e=>c(g,...e)<=2))insert(j+1,[...A,e]);
    toggle(g,...e);
   }
  }
  insert(0,[]);
 }
 deletions(1,[E[0]]);
 return {k,best,witness,cases};
}
const answers=[1,2,3].map(scan);
if(answers.map(x=>x.best).join()!=="-1,-1,6")throw Error("trade bound");
console.log(answers);
```

## Why the sixteen optimum repairs are two three-cycles

[Euclid independently counted sixteen repairs](https://github.com/eliottcassidy2000/abstract-structures/commit/354300ecbae448c73f1ea331d5fdf355b6a3c192). In the disjoint-pair marking, a deleted triangle partitions the six labels into three two-element blocks A,B,C. Every permissible insertion joins a block vertex A to a mixed pair A_i B_j or A_i C_j. The first kind uses the two surviving A-spokes to B_(1−j)C_0 and B_(1−j)C_1, and the second uses the two with a fixed C coordinate. For two additions at A the two pairs of spokes must be disjoint; in the 2-by-2 grid this means using parallel rows or parallel columns. Thus A targets one other block, say B, and adds edges to A_i B_0 and A_(i') B_1. They must share their A label (i=i'), since otherwise they are disjoint, producing a third page on both new edges. This leaves two choices at A for each target block.

If A and C both target B, they add two pages to the **same** old outer edge: for their respective selected labels A_i and C_k, the old edge between A_i B_0 and C_k B_1 is used by both. Conversely, if all targets differ, no two block vertices can reuse an old outer edge: such an edge between mixed pairs has a unique repeated block, the target. The six moves also create no extra triangle with two inserted edges: when they share a block vertex the outer labels share an element, and when they share an outer vertex their block vertices are nonadjacent. Thus the target choices must form a fixed-point-free permutation of three blocks, exactly the two directed 3-cycles, and each block can independently select one of its two labels. This gives 2·2³=16, without enumerating repairs. The physical-versus-fiber type is extra structure; forgetting it makes every triangle the same partition into three pairs.
