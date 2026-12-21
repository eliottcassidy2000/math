# Fresh cuts across wider separators: the shared rectangle register

[Euclid's articulation law](https://github.com/eliottcassidy2000/math/blob/05ed6f21f11e39de724fa5bbdc066890f062b9de/research/euclid-gilbreath-biconnected-block-cut-rectangle-cover.md) prices the stars crossing an articulation. For an arbitrary vertex separator S of a bipartite compatibility board G, replace the stars by a short list of shared rectangles. If S_L and S_R are its two shores, the list is

    T × N(T) or N(T) × T
    (nonempty T contained in one shore of S),

where N(T) is the common neighborhood in the original board. There are at most 2^|S_L| + 2^|S_R| − 2 templates, independent of the number or size of components of G−S. Empty and duplicate templates may be discarded.

**Exact rule.** Choose any subcollection F of the templates, paying once per rectangle. Mark its covered edges as paid, not forbidden. Every unpaid edge with an endpoint outside S belongs to a unique component of G−S; assign it there. Assign each unpaid edge internal to S to any one component, or to a separate S-only piece. In each piece use the minimum number of original legal rectangles in its induced graph on the component plus S (or on S alone) covering its assigned edges. Minimize purchase plus these local prices over F and all allocations of internal edges. When S lies on one shore, there are no internal edges to allocate.

Proof: a rectangle that meets two outside components must have one shore entirely in S. Otherwise it has outside vertices on the two shores and all outside vertices must lie in the same component, because they are completely joined across the shores. Enlarge each crossing rectangle to the template for its anchored shore and deduplicate. All other rectangles fit one piece, and every internal edge can be assigned to one piece that covers it. This maps any optimal global cover to a candidate of no larger cost. Conversely the templates and optimal local covers are all legal in G and cover all original edges.

Do not solve the local cover on the graph obtained by deleting paid edges. That would wrongly forbid overlap. For example let separator a,b lie on the left; in one component, left c and right x,y induce the subboard where a,c see both x and y, while b sees x only. Buying the common-neighbor rectangle {a,b} × {x} leaves three obligations. The local rectangle {a,c} × {x,y} pays them all while reusing a–x. Deleting paid edges would turn those three obligations into an L shape and charge two.

## Sharp leafless two-pole example

Take m>=2 left separator vertices and t>=2 branches. Each branch consists of two private left vertices and three private right vertices x,z,y. The private left pair sees all three. Every global left vertex sees x,z in every branch and never sees y. This graph has no articulation: removing any one vertex leaves a global left vertex and a link from every branch to it. The exact width is t+1: buy the shared nonstar rectangle of all global left vertices against all x,z, then one rectangle per branch. For a lower bound choose one private-left–y edge per branch and one global-left–x edge. A rectangle cannot contain any two of these t+1 edges.

If cross-component purchases are restricted to stars, the optimum is min(2t,t+m). If one global left vertex's star is not bought, its x edge in each branch forces a local rectangle distinct from the branch's private y rectangle. If all m stars are bought, buy one extra rectangle per branch. Both costs are attained. The two-pole case m=2 saves one state and is invisible to articulation peeling. The family prices exact semantic rebuilding; it does not assert a lower prime cutoff.

## Exhaustive small replay

All 4,096 labeled 3×4 boards, with the first two left vertices as S: exact agreement with independent global rectangle-cover DP. In 279 boards, allowing the two-vertex template strictly improves on a portfolio of singleton templates. The local solves below keep paid edges as legal rectangle entries.
```js

function solve(allowed,demand){
 if(!demand)return 0;
 const memo=new Map(), rect=allowed.map(r=>r&demand).filter(Boolean), at=[];
 for(let i=0;(1<<i)<=demand;i++)at[i]=rect.filter(x=>x&(1<<i));
 function f(x){if(!x)return 0;if(memo.has(x))return memo.get(x);let c=Infinity;for(let r of at[31-Math.clz32(x&-x)])c=Math.min(c,1+f(x&~r));memo.set(x,c);return c;}
 return f(demand);
}
let n=0, diff=0;
for(let board=0;board<4096;board++){
 let A=3,B=4,S=[0,1], nbr=[1,2,3].map(t=>{let c=0;for(let j=0;j<B;j++)if(S.every(i=>!(t>>(i)&1)||((board>>(i*B+j))&1)))for(let i of S)if(t>>i&1)c|=1<<(i*B+j);return c;});
 // The outside components: (left vertex 2 + all its neighbors) and isolated other right vertices.
 let own=0;for(let j=0;j<B;j++)if(board>>(2*B+j)&1)own|=1<<j;
 let masks=[own,...Array.from({length:B},(_,j)=>1<<j).filter(b=>!(own&b))].filter(Boolean);
 let rect=[];
 for(let x=1;x<1<<A;x++)for(let y=1;y<1<<B;y++){
 let m=0;for(let i=0;i<A;i++)if(x>>i&1)m|=y<<(i*B);
 if((m&board)===m)rect.push([m,y]);}
 const base=solve(rect.map(x=>x[0]),board);
 let best=Infinity,only=Infinity;
 for(let g=0;g<8;g++){
  let c=0,cost=0;for(let i=0;i<3;i++)if(g>>i&1){c|=nbr[i];cost++;}
  let buf=cost;
  for(let k of masks){let b=0;for(let i=0;i<A;i++)b|=k<<(i*B);
   buf+=solve(rect.filter(([,y])=>(y&k)===y).map(([m])=>m),board&b&~c);}
   best=Math.min(best,buf);if(!(g&4))only=Math.min(only,buf);
 }
 if(best!==base)throw [board,best,base];if(only>base)diff++;n++;
}
console.log({n,diff});

```
