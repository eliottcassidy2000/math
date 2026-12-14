# Erdős #600: reverse packet matching and an unbounded gap from the zero-cross cut

The [live-slot optimizer](https://github.com/eliottcassidy2000/math/blob/7cb640dc4f978d8d4bc56135d49fad584de98fdd/research/erdos600_exact_local_clone_matching_with_live_slots_20261214.md) fixes the receiver link and chooses donors. The [partial packet cut](https://github.com/eliottcassidy2000/math/blob/3ffd10749b2fa2137c49c8550d52f412f441daf1/research/erdos600_partial_packet_clone_min_cut_20261214.md) chooses both sides but forbids all retained cross edges. There is a reverse polynomial optimizer: **fix the set of copied donor packets and optimize which receiver packets to retain, allowing every legal isolated cross edge**. On actual cap-one hosts, the zero-cross restriction can miss arbitrarily large gains, even when no donor can be copied with the entire receiver link intact.

## Reverse exact optimizer

Write u for the donor, v for the receiver; assume they are nonadjacent. Let R be the old receiver link matching, and fix a selected set D₀ of donor pairs. A packet consists of the center, a matched pair of neighbors and all three triangle edges. Retiring a receiver packet removes its three old edges. Copying a donor pair adds its two spokes, except those already present from retained receiver packets. The exclusive endpoints are in the symmetric difference of N(u),N(v); common endpoints are independent and each has at most its one mate from each side. Consequently both sides of the selected exclusive cross graph may have degree at most one, exactly as in the cut paper, but cross edges of degree one don't have to be suppressed. Old edges not incident to v already have their unique old page unless their entire packet was retired; deleted base edges cannot touch a donor triangle, because u and v are nonadjacent and each old edge has only one page.

Take each copied exclusive donor endpoint as a live slot. For a receiver pair, inspect the cross neighbors of each exclusive endpoint among those slots. Discard the receiver pair as a candidate for retention if an endpoint has two or more such neighbors, or if both endpoints touch the same slot. The latter test, though redundant when the two old endpoints are matched and their joining edge already has a page, makes the construction valid at the abstract capacity level too. Every remaining pair claims zero, one or two distinct slots; turn it into one matching edge, padding with private dummy endpoints where needed. Give it weight 3 minus 1 if its common endpoint is also on a copied donor pair (each pair has at most one common endpoint).

The exact optimum for this fixed D₀ is
```
2 |D₀| − 3 |R| + maximum matching weight.
```
Indeed the constant is the gain when retiring all receiver packets. Keeping a receiver saves three deletions, minus the duplicate-spoke charge if applicable. Tests internal to each pair were already done; the only interaction left is that a copied donor endpoint may see at most one retained exclusive receiver endpoint. Disjoint matching edges enforce exactly that condition. This is polynomial for each fixed set D₀, including the simple choice of all donors. It does not claim polynomial optimization when both sides vary.

There is a complementary bounded-budget exact search when both sides vary. Start with all donor pairs copied and all receiver pairs retained. If an exclusive endpoint of a chosen pair sees two exclusive endpoints on the other side, the associated two cross edges cannot both remain. Branch by turning off any packet incident to those edges, at most three choices. A feasible completion must do at least one of them. Stop on a legal state: turning off more packets can only lower the gain, since turning off a donor costs at least one net spoke and turning off a receiver costs at least two net edges, even after its duplicate-spoke charge disappears. A budget of b turned-off packets gives an exact optimum in that budget in O(3^b) times a polynomial check. This branch does not establish a small budget for extremizers.

## An unbounded separation from the min-cut subfamily

For m≥2 choose m donor pairs and m+1 receiver pairs, all exclusive. Mark one endpoint in each pair. Let donor mark i be joined to both receiver mark i and a single shared receiver mark 0. Supply each of these 2m cross edges its own private page vertex. Keep the original triangles of all pairs at u and v. The graph is cap one: marked endpoints are independent within each side, unmarked endpoints carry only their packet edges, and the cross pages are all private.

Keeping every receiver blocks every donor (each mark would give two crosses). Clearing every receiver and copying everything gives loss m+3. In the zero-cross cut, copying j>0 donors forces j+1 receiver retirements, so even the best such gain is negative; optimum there is zero. Instead **clear just receiver packet 0** and copy all m donor pairs. The retained cross edges form a matching and the exact gain is 2m−3. At least one receiver must retire if any donor is copied, so this is also the true optimum over the entire two-sided packet family on this host. Thus the reverse matching certifies a gap growing with m, not a constant loss for replacing live contacts by prohibitive arcs.

## Exact checks and archive inputs

The replay enumerates kept receiver subsets independently and compares the slot-matching formula on 512 fixed-donor cross ledgers, plus seven structured instances. Exponential enumeration in this small independent check is not required by the optimization theorem.

```javascript
let state=603;
const rand=()=>{state=(Math.imul(1664525,state)+1013904223)>>>0;return state/2**32;};
function valid(C,R,D){
 const a=new Set(R.flatMap(i=>[2*i,2*i+1])),b=new Set(D.flatMap(i=>[2*i,2*i+1]));
 return [...a].every(x=>C[x].filter(y=>b.has(y)).length<=1)
    && [...b].every(y=>[...a].filter(x=>C[x].includes(y)).length<=1);
}
function reverse(C,r,D,overlap){
 let copy=new Set(D.flatMap(i=>[2*i,2*i+1]));
 const E=[];
 for(let i=0;i<r;i++){
   const P=[C[2*i].filter(y=>copy.has(y)),C[2*i+1].filter(y=>copy.has(y))];
   if(P.some(A=>A.length>1)||(P[0].length&&P[1].includes(P[0][0])))continue;
   E.push([P[0][0]??(-2*i-1),P[1][0]??(-2*i-2),3-Number(D.includes(overlap[i]))]);
 }
 function wm(i,T){
   if(i===E.length)return 0;
   const [x,y,w]=E[i],none=wm(i+1,T);
   return T.has(x)||T.has(y)?none:Math.max(none,w+wm(i+1,new Set([...T,x,y])));
 }
 return 2*D.length-3*r+wm(0,new Set());
}
for(let t=0;t<512;t++){
 const r=1+(t%5),d=1+(Math.floor(t/5)%5);
 const C=Array.from({length:2*r},()=>Array.from({length:2*d},(_,i)=>i).filter(()=>rand()<0.24));
 const D=Array.from({length:d},(_,i)=>i).filter(()=>rand()<0.7);
 const overlap=Array.from({length:r},(_,i)=>i<d&&rand()<0.5?i:-1);
 let best=-Infinity;
 for(let m=0;m<2**r;m++){
   const R=Array.from({length:r},(_,i)=>i).filter(i=>m>>i&1);
   if(valid(C,R,D))best=Math.max(best,2*D.length-3*(r-R.length)-R.filter(i=>D.includes(overlap[i])).length);
 }
 if(reverse(C,r,D,overlap)!==best)throw Error("matching mismatch");
}
for(let m=2;m<=8;m++){
 let r=m+1,d=m,C=Array.from({length:2*r},(_,x)=>x===0?Array.from({length:m},(_,i)=>2*i):x%2===0?[x-2]:[]);
 let D=Array.from({length:d},(_,i)=>i),overlap=Array(r).fill(-1);
 if(reverse(C,r,D,overlap)!==2*m-3)throw Error("unbounded separation");
}
console.log("512 exact random comparisons and 7 structured checks");
```

- The [November prime square-sum partner law](https://github.com/eliottcassidy2000/math/blob/418329f059cf1e4a323deed670c4aaebf90780e3/01-canon/theorems/THM-4860-the-prime-square-sum-graph-is-bipartite-by-residue-mod-4-two-primes-1-mod-3-are-never-adjacent-chebyshev-bias-obstruction-to-prime-square-sum-paths-none-below-615731-and-the-25-primes-below-100-by-ogg-layer.md) starts with marked, admissible partners rather than unfiltered edges. Our filtering similarly occurs before optimizing, but the object selected here can be represented by one edge per packet rather than a full path.
- [July balanced cut/flip rank](https://github.com/eliottcassidy2000/math/blob/dfd46d3b51b7af70d5847ddbff7ed47b6af7aec0/05-knowledge/hypotheses/HYP-3803-flip-rank-balanced-cut-shape-n6-transition.md) has a first order where an attractive cut-shaped template stops accounting for the whole range. Our separation is not a numerical coincidence of those small orders: a legal residual matching accounts for gains growing with m.
- The [October compulsory square-sum port](https://github.com/eliottcassidy2000/math/blob/214586af6c8803d8b21959951e8f151e64bff36f/05-knowledge/results/session32_square_monster_20261023/ports/PORT_TRANSFER.md) distinguishes a whole forced port from its innocent outside continuation. Here the one shared receiver mark is the port to clear; keeping the other marks is what creates the gain.

The [marked legality atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/992fdb914e4195541b24d1f10acb4745113b8660/concepts/joint-switch-legality/README.md) suggested keeping endpoint labels through the quotient. The remaining target is to force a positive matching surplus growing without bound on actual extremizers; the constructed hosts neither prove nor refute that.
