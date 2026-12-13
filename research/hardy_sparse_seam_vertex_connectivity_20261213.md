# Vertex connectivity of sparse edited seam graphs

Start with eight t-vertex cliques on the parallel affine fibers of a marked binary optimum, and edit k different rows by nonzero covectors. Let c be the number of edits whose covectors are nonzero on the common fiber direction. For each of the other edits at row x, let S_x be the five fiber labels consisting of its own and the four foreign labels to which the edit adds all its incident comparisons. For t≥4k+2 the vertex connectivity of the **bad-pair graph** is exactly
```
κ = c + min_i #{x : x is an annihilator edit and i ∈ S_x}.
```
Take κ=0 if the graph is already disconnected. Moreover every minimum vertex cut consists entirely of edited rows. If every edit is cheap, κ=k and the edited set is the unique minimum cut. This complements [the pathwidth and treewidth separation](https://github.com/eliottcassidy2000/math/blob/0b706f7a95a78e9bf4db8b4dd487cee90f9378d5/research/seam-fourth-two-apex-treewidth-pathwidth.md); it measures connectivity, not a decomposition width or strong tournament connectivity.

## Contract the eight untouched clique interiors

Delete the edited rows provisionally. The unedited vertices in each fiber still form a clique. A cheap edited row sees unedited neighbors in all eight cliques: before omitting the edited vertices, exactly half of each fiber is joined to it (except that its own row is excluded). For an annihilator edit it sees every unedited vertex in each of exactly five cliques, those in S_x, and none in the remaining three. This depends only on the covector's action on the three-bit quotient, not the pair correction among edits.

Now consider removing at most k vertices. Each clique retains unedited vertices. For each surviving cheap center, each of its eight neighbor sets has at least t/2−2k unedited vertices still present: count the possible losses from the original t/2 by omitting up to k edited vertices, then up to k removals. Thus every surviving attachment is still present in the contracted picture. The same holds directly for each surviving annihilator center and its five attachments. Hence any cut of at most k vertices that disconnects the graph must separate the eight contracted clique vertices into at least two parts. Every component contains at least one clique vertex, since every surviving center is attached to at least five.

Choose a part with at most four clique labels and a label i in it. Any edited vertex attached to i has at least five distinct attachments before removal. It must therefore have been removed. This requires at least c+#{x : i∈S_x} removals. Conversely remove all attached edited vertices for a label minimizing this number. The unedited remainder in that fiber is isolated from the rest, giving the matching upper bound. Equality in the lower bound leaves no room for the removal of any unedited vertex. Edges between edited rows do not affect this argument.

For one cheap edit this gives the cut vertex of the second-level graph. For one annihilator edit there are three fiber labels outside its five-site support, so κ=0 as seen at the third level. For several edits it shows that the harmless-looking fiber observing the fewest centers, rather than the strongest center or the total cost, controls the exact connectivity.

## Small exact construction checks

The script builds a graph of two edited rows on 128 rows for cheap/cheap, cheap/annihilator, and annihilator/annihilator edits. It checks every vertex deletion of size at most two against the formula. These are controls for the graph result, not small-size claims about which costs are optimal.

```js
const q=128,t=16,loc=[0,16],phi=x=>Math.floor(x/t);
const dot=(a,b)=>{let x=a&b,p=0;while(x){x&=x-1;p^=1;}return p};
for(const masks of [[1,3],[1,16],[16,48]]){
 const L=x=>x===loc[0]?masks[0]:x===loc[1]?masks[1]:0;
 const g=Array.from({length:q},(_,x)=>Array.from({length:q},(_,y)=>y).filter(y=>x!==y && ((phi(x)===phi(y))!==Boolean(dot(L(x)^L(y),x^y)))));
 const pred=Math.min(...Array.from({length:8},(_,i)=>loc.reduce((z,x,j)=>z+((masks[j]&(t-1))!==0||phi(x)===i||dot(masks[j],x^(t*i))?1:0),0)));
 let best=3,cuts=0;
 const test=(a,b,count)=>{
   const start=[0,1,2].find(x=>x!==a&&x!==b),todo=[start],mark=new Uint8Array(q);mark[start]=1;
   for(const x of todo)for(const y of g[x])if(y!==a&&y!==b&&!mark[y]){mark[y]=1;todo.push(y);}
   if(todo.length===q-count)return;
   if(count<best){best=count;cuts=0;}
   if(count===best){cuts++;if(a>=0&&!loc.includes(a)||b>=0&&!loc.includes(b))throw Error("ordinary row in minimum cut");}
 };
 test(-1,-1,0);
 if(best>0)for(let a=0;a<q;a++)test(a,-1,1);
 if(best>1)for(let a=0;a<q;a++)for(let b=a+1;b<q;b++)test(a,b,2);
 if(best!==pred)throw Error({masks,best,pred});
 console.log({masks,best,cuts});
}
```
