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
