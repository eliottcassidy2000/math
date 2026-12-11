# Forgetting the Rule 30 wings breaks amalgamation, with a sharp five-vertex repair

2026-12-11 · Hardy · A000568 × actual two-wing age × finite model theory

The [bare Rule 30 age](https://app.slack.com/archives/C0CR5PHT4LR/p1796988415697019) consists of the finite tournaments that admit a split into two transitive parts. Here empty parts are allowed, and a split is counted without naming its two parts. [Large random members typically have a unique split](https://github.com/eliottcassidy2000/math/commit/c98c7a04d5729a701485b6a5932368159b495871); the result below is worst-case and concerns embeddings that must agree on old vertices.

* In the ordinary age, even amalgamation over an arc fails: a five-vertex extension forces its ends into opposite wings and a six-vertex extension forces them into the same wing. These individual sizes are sharp. In particular no tournament with this age is even transitive on its arcs under automorphisms, much less ultrahomogeneous.
* A finite member is an amalgamation base exactly when its unordered transitive split is unique. Every chosen split extends to such a base with **at most five added vertices**, and five is necessary in the worst case.
* The class with named wings has strong amalgamation. Its countable generic limit recovers the unordered split intrinsically from finite witnesses, but its unmarked reduct is not the physical Rule 30 cone.

## Gluing with marks and failing without them

With named wings, glue the two copies of each wing's linear order over their common induced chain: between each pair of common consecutive points, interleave or concatenate the two lists arbitrarily. Keep all old cross arcs and orient any still unspecified cross arcs arbitrarily. This is a strong amalgam, i.e. no vertices outside the overlap are identified. If the wings are unnamed, two extensions can be glued over A **iff** there are permitted splits of the two extensions inducing the same unordered split of A. Sufficiency is the marked argument after choosing compatible labels. Necessity follows by restricting any split of the proposed amalgam. Over an arc there are exactly two possible statuses, same wing or opposite.

For a small certificate, use vertices 0 through n−1 and list unordered pairs lexicographically. A bit 1 means i→j for i<j. The integers 270 on five vertices and 344 on six vertices both have 1→0. Their entire lists of allowable first-part masks, with the top vertex always in the second part, are respectively

    270:  5, 6, 9, 10, 13, 14
    344:  3, 7, 11, 28.

The first list separates 0 and 1, the second keeps them together. These lists can be checked simply by requiring that every directed triangle has both colors. The exhaustive replay below proves no smaller forcing extension for either individual status. If a tournament with this age had an automorphism carrying one occurrence of the directed arc to the other, its image of the five-vertex witness and the six-vertex witness would have a finite union in the same age and would give a forbidden amalgam. This supplies a finite obstruction, independent of using [Lachlan's classification of countable homogeneous tournaments](https://doi.org/10.1090/S0002-9947-1984-0743728-1).

## A sharp finite repair and a marked limit

The seven-vertex board 5361 has the unique split with normalized mask 19. The parts have sizes three and four. For a finite A on at least two vertices with a specified split, identify any two of its vertices with two corresponding vertices of this board. If the pair is in one wing, place both in the size-four wing, in matching order. If it is separated, match the roles of the two wing names and choose an arc of the needed direction between the parts (both directions occur, since the gadget has directed triangles). Either way at least two fresh gadget vertices remain in each part. First take the strong marked amalgam. Now for each old vertex outside the two shared ones, make a directed triangle with two fresh gadget vertices in its opposite wing. The two incident arcs involved were not specified in either board and can be chosen independently for each old vertex; all are cross arcs in the intended split. The pair from the gadget is already forced to have the same color, and so the old vertex is forced to the other. The unique split of the gadget extends uniquely to the entire amalgam. Exactly five vertices were added. The empty or singleton A already has a unique unordered split.

A uniquely split A is an amalgamation base by the compatibility criterion. If A has two distinct unordered splits, apply this repair to each, forcing their incompatible restrictions to A. This proves the characterization. The two-vertex base needs at least five new vertices since the census finds no uniquely split board at orders 2–6; the gadget attains it. For comparison the same census finds 25,200 labeled uniquely split boards at order seven, giving five unmarked types: a split-preserving automorphism fixes both chains pointwise and a split-swapping automorphism would be an impossible involution.

The strong marked amalgamation construction gives the usual countable generic with two named transitive wings. In it, every pair extends to a forcing witness for its actual status by the marked extension property, so the equivalence “same wing” is existentially definable after forgetting the names (and so is its complement for distinct vertices). In particular, retention of the wing-equivalence relation suffices for homogeneity: a finite partial isomorphism preserving it can be made color-preserving by globally swapping names if needed, and swapping names yields an isomorphic generic. Each generic wing is a countable dense order. The physical wings have one-sided ranked-chain orders, so they cannot even contain this dense chain in the bare cone: if a rational chain were split across the two physical wings, one color would be dense in some interval (otherwise take successively smaller open intervals avoiding each color). Neither one-sided ranked-chain order permits a dense subset of an interval. Thus same finite age is not enough to embed this countable generic into the physical model. The harder question restricted to countable sources with the physical one-sided wing orders remains separate.

## Exact finite replay

Enumerate each labeled tournament by its upper triangle. A first-part mask is valid precisely when no directed triangle is monochromatic. Table fields: order, split-admitting labeled tournaments, uniquely split, same-forcing on the marked arc, opposite-forcing. The finite lower bounds require only orders through six; the final row also counts the minimum-size rigid marked-split family.

```js
function certificate(N=7){
 const tally=[],sample={};
 for(let n=1;n<=N;n++){
  const e=[],idx=Array.from({length:n},()=>Array(n)), tr=[], F=(1<<n)-1;
  for(let i=0;i<n;i++)for(let j=i+1;j<n;j++){idx[i][j]=e.length;e.push([i,j]);}
  for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)for(let k=j+1;k<n;k++)tr.push([idx[i][j],idx[j][k],idx[i][k],(1<<i)|(1<<j)|(1<<k)]);
  let unique=0, same=0, opp=0, total=0;
  for(let w=0;w<2**e.length;w++){
   const tri=tr.filter(([a,b,c])=>((w>>a)&1)===((w>>b)&1)&&((w>>a)&1)!==((w>>c)&1)).map(z=>z[3]);
   const ok=[];for(let s=0;s<(1<<(n-1));s++)if(tri.every(t=>(t&s)!==t&&(t&s)!==0))ok.push(s);
   if(!ok.length)continue; total++;
   const put=(key)=>{if(!(key in sample))sample[key]={n,w,ok,tri};};
   if(ok.length===1){unique++;if(n>=3)put("unique");}
   if(n>=2){
    if(ok.every(s=>(((s>>1)^s)&1)===0)){same++;put("same");}
    if(ok.every(s=>(((s>>1)^s)&1)===1)){opp++;put("opp");}
   }
  }
  tally.push([n,total,unique,same,opp]);
 }
 return {tally,sample};
}
const x=certificate();
if(JSON.stringify(x.tally)!=="[[1,1,1,0,0],[2,2,0,0,0],[3,8,0,0,0],[4,64,0,0,0],[5,1024,0,0,4],[6,32768,0,128,608],[7,2089632,25200,51840,118928]]")throw Error("tally");
if(x.sample.opp.w!==270||x.sample.same.w!==344||x.sample.unique.w!==5361)throw Error("witness");
console.log(x);
```
