# The two-mark odd-cycle rule survives parallel paths

The [one-port cactus theorem](https://github.com/eliottcassidy2000/math/blob/80228bcdb964c5b3dd884eabfab5b1d5afe51f7a/research/split-witt-cactus-double-fiber-frontier.md) accommodates blocks that meet at one vertex. Here one block may instead have **two shared vertices** u,v with any number of internally disjoint connecting paths (a generalized theta graph). As before, the base support has no distance-one pairs, its constraint edges are distance-two pairs, and each site has one suffix point (a singleton) or one suffix-square edge (a double). Neighboring suffix sets must be disjoint.

Let t be the number of singleton terminals among u,v. For each path let m(P) be its number of interior singletons. Then the prescribed multiplicities lift exactly when
```
t + min_(P even) m(P) + min_(P odd) m(P) ≥ 2.
```
An empty minimum is infinite. This is exactly the rule of at least two singleton sites on every odd cycle. Unlike cactus gluing, odd cycles here share entire paths, so applying the one-port block product independently to cycles would not be sound.

## Exact repair across the two shared terminals

Necessity follows by restriction to each odd cycle. If all paths have the same parity then the graph is bipartite and the all-double assignment alternates complementary dominoes; downgrade any designated double afterwards. In the mixed case, write T for taking the complementary domino.

- **Two singleton terminals.** Give them two adjacent labels. On any path with double interiors, even length means the two end-neighbor dominoes agree, while odd length means they are complements. The two adjacent labels can be simultaneously placed in either of the required situations: the same allowed edge in the even case and opposite parallel edges in the odd case (use the orientation that separates the labels). A length-one path only needs distinct terminal labels, which we have. Downgrade any additional marked vertices.
- **One singleton terminal.** The displayed quota means one entire parity class of paths has at least one marked interior site on every path. Treat that class as repaired, ignoring extra interior marks for now. Give the double terminal domino D and give the singleton terminal a label in T^b D, where b is the parity of the other class. Each path in the other class now works with all interior doubles. On a repaired path, retain one marked interior singleton w. If w is adjacent to the singleton terminal, its allowed list from the double-terminal side is also T^b D, so choose the other point in that edge. Otherwise use dominoes perpendicular to D on the segment between the singleton terminal and w, with the phase that avoids the terminal's label; then w has exactly one allowed label at the intersection of its two perpendicular allowed edges. Restore further singleton marks by downgrading.
- **No singleton terminals, both path minima positive.** Give the two terminals perpendicular dominoes. Keep just one marked interior singleton on each path. Alternate complements inward from both terminals. The two perpendicular allowed edges meeting that singleton intersect in exactly one point, independently on each path.
- **No singleton terminals, one path minimum zero.** The other parity class must have at least two marked interior sites on every path. Put (D) and (T^b D) at the endpoints, where b is the parity of the first class. Keep just two marked interior sites on each repaired path. If adjacent, their outer double runs supply the same allowed list (the path has opposite parity), so use different labels in it. If not adjacent, alternate perpendicular dominoes on the middle section between them, yielding one allowed label at each marked site. Again extra singleton conversions only relax constraints.

In each case the paths agree on both terminal labels simultaneously. Their interiors have no interpath edges, so the entire assignment is legal.

## Exact minimum and actual cube example

If both parities occur, the optimum without prescribed costs is two singleton sites (take the two terminals). With nonnegative costs, minimize over the four terminal type pairs and the three possible quota splits between the parity classes. For a quota a in one parity class, choose the a cheapest interior sites independently on each path of that class. This gives an exact linear-time two-terminal-block subroutine after keeping the two cheapest interior costs of each path. The one-port block gluing theorem then also covers graphs assembled from cactus and generalized theta blocks.

For a concrete binary example, the following three paths of lengths four, four and five give an induced distance-two graph, with words encoded as bitmasks:
```
0,48,51,63,15
0,192,195,207,15
0,768,771,1799,1031,15
```
They have no distance-one pair. In particular the two odd cycles share the whole five-edge path, and two carefully placed interior singleton sites there pay both quotas.

## Direct replay on small abstract theta blocks

```js
const packs=[[2,2,3],[2,3,3],[2,3,4],[1,3,4],[2,2,2],[3,3,4],[2,2,3,3]];
let checked=0;
for(const lengths of packs){
 let n=2;const P=lengths.map(l=>[0,...Array.from({length:l-1},()=>n++),1]);
 const E=P.flatMap(P=>P.slice(1).map((x,i)=>[x,P[i]]));
 for(let s=0;s<1<<n;s++){
  const N=Array.from({length:n},(_,i)=>s>>i&1?[1,2,4,8]:[3,5,10,12]);
  const V=new Int8Array(n);
  function rec(i){if(i===n)return true;for(const d of N[i]){if(E.every(([a,b])=>i===a?!(d&V[b]):i===b?!(d&V[a]):true)){V[i]=d;if(rec(i+1)){V[i]=0;return true}}}V[i]=0;return false;}
  const h=s&1?1:0,h1=s>>1&1;
  const min=(p)=>Math.min(...P.filter(x=>(x.length-1)%2===p).map(x=>x.slice(1,-1).filter(y=>s>>y&1).length));
  const pred=h+h1+min(0)+min(1)>=2;
  if(pred!==rec(0))throw Error([lengths,s,pred]);checked++;
 }
}
if(checked!==1376)throw Error(checked);
```

This is an exact finite two-terminal lifting rule. It does not settle liftability on general graphs or cross-prime descent.
