# The 3,714-gap saturated frontier through span 1,496

[Littlewood's eight-terminal regrouping](https://github.com/eliottcassidy2000/math/blob/1add4051969392a3c82804041f99bc1be1570037/research/littlewood-gilbreath-clustered-apex-four-through-eleven-lies.md#eight-terminal-replay-twelve-through-forty-three-lies) established the exact fixed optimum through h=43, with h silent lies, interval span h and h extra endpoints. The overlap at 44 and every later overlap before the fixed left anchor can be handled without enlarging the terminal blocks or enumerating their odd cuts.

Keep the eight original four-terminal blocks, each a translate of {0,1,8,9}. Let T be all 32 terminals, k=2h+1, 4≤h≤1496. Call an outer fringe t_min−h or t_max+h of one block *private* only if no terminal of a different block is within h of it. Let F be the sorted private fringes and let M be the size of a maximum matching between fringes at distance at most h. Then the exact optimum is
```
k·|T| − #{unordered terminal pairs of distance ≤h} + |F| − M.
```
The formula covers every span before the first terminal is within h of the fixed anchor. It uses the same distinct physical reads as the predecessor.

| h | Optimum |
|---:|---:|
| 43 | 2678 |
| 44 | **2740** |
| 46 | 2868 |
| 64 | 4020 |
| 128 | 8044 |
| 256 | 16180 |
| 512 | 32564 |
| 1024 | 65330 |
| 1496 | **95538** |

## Proof without regrouping

The singleton cuts force every incident edge at every terminal. The terminal-pair correction avoids double-counting shared edges, even across block boundaries. A private fringe f incident to its outer terminal t has forced degree one: even within its own block only t reaches it. The cut {f,t} therefore has k−1 forced reads. Each extra edge can repair at most two such cuts, and can repair two only by joining their private fringes. Hence at least |F|−M extras are needed. Conversely install such a matching and add spokes at the unmatched private fringes.

For any one original block, use only the edges incident to its own four terminals. Every odd terminal cut has at least k−1 of these edges. Adding both of its outer fringe spokes raises that guarantee to k. Here is the local argument, unchanged by overlap: on whichever side contains exactly one of the four terminals v, find edge-disjoint paths to the other terminals. A neighboring terminal gives a direct edge. An ordinary neighbor shared with another terminal gives a two-edge path ending at that other terminal. The direct spoke at v gives a two-edge route through the root. Each ordinary neighbor is shared except the possible extreme outside fringe of v. For v at position 1, the only possible neighbor not already covered by position 0 is position h+1, which is within h of position 8; the case at position 8 is its reflection. For v at position 0 or 9, the exception is exactly its outer fringe. Adding its spoke completes one more path through the root, using a different terminal-to-root edge. Here “ordinary” means not a terminal of this block, not globally unmarked.

A target-changing cut has an odd number of odd blocks. If at least three are odd, their local counts can count any forced edge at most twice, so the total is at least ceil(3(k−1)/2)≥k. If exactly one is odd and has only k−1 local forced crossings, at least one of its two optional fringe spokes would cross the cut. Let f be that fringe (on the side away from the root). There are three cases:
1. The spoke is installed, so it crosses.
2. The fringe is private and partnered by the matching. The matching edge crosses, or its other end is away from the root too. In the latter case the forced path from the other fringe to its outside terminal and then to the root crosses independently of the odd block.
3. The fringe is not private. It is within h of a different block's terminal, or is itself such a terminal. Use that outside terminal's forced path or spoke to the root. Both edges of that path, when present, have endpoints outside the odd block, so this crossing is not already counted even if the forced graphs overlap.

This proves distance k for every target-changing cut. For the matching on sorted fringes, greedily match the first two if they are within h; otherwise the first cannot match any. An optimal matching can be exchanged to contain the first pair whenever it is legal: if both were matched to later points, their later partners are themselves within h. This proves the simple implementation below. Zero reads are still enough for the original prime-2 wall; this counts the separate normalized apex readout.
```js
const G=[1498,1506,1530,1538,1626,1634,1658,1666,3546,3554,3578,3586,3674,3682,3706,3714];
const T=G.flatMap(x=>[x-1,x]), clusters=Array.from({length:8},(_,i)=>T.slice(4*i,4*i+4));
function budget(h){
 const terminalPairs=T.reduce((n,a,i)=>n+T.slice(i+1).filter(b=>b-a<=h).length,0);
 const privateFringes=clusters.flatMap((c,i)=>[c[0]-h,c[3]+h].filter(x=>!clusters.some((C,j)=>j!==i&&C.some(t=>Math.abs(x-t)<=h)))).sort((a,b)=>a-b);
 let match=0;for(let i=0;i+1<privateFringes.length;i++)if(privateFringes[i+1]-privateFringes[i]<=h){match++;i++;}
 const required=T.length*(2*h+1)-terminalPairs;
 return [h,required,privateFringes.length,match,required+privateFringes.length-match];
}
for(const [h,n] of [[4,288],[8,516],[11,700],[12,760],[43,2678],[44,2740],[128,8044],[1496,95538]])
 if(budget(h).at(-1)!==n)throw Error(h);
```
