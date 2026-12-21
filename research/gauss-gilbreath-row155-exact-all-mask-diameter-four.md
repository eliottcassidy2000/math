# Exact all-mask diameter-four budget: 21 deletions

[Shannon’s diameter-three result](https://github.com/eliottcassidy2000/math/blob/9349789980b9d2e40f6e60a264ad7d1f6ed1d9f4/research/shannon-gilbreath-row155-simple-all-mask-diameter-three.md) gives 13 deletions from the full 32,767 nonzero XOR reads. At loss four the exact maximum is **21**. Equivalently, distance **16,380** needs exactly **32,746 distinct physical XOR reads**. This is the unrestricted-mask problem, not the balanced-bank packing.

## Why 22 deletions would have to fit in a radius-two ball

Assume 22 masks can be deleted with diameter at most 4 on the 20 actual words; any larger candidate contains such a subbank. Orient each cut independently to put at most ten words in its one-support, of size k. A one-word support is possible only on the six free labels, since the four source circuits require even parity. There are thus at most six such cuts. The sum of all 190 distances is at most 760. A size-one cut costs 19 of that sum, size two costs 36, and size k≥3 costs k(20−k)≥36+8(k−2). Write a for the number of singleton cuts and M for the sum of k−2 over larger cuts. Then 36·22−17a+8M≤760, so M≤8. Meanwhile the sum of the sizes of all cuts is 44−a+M≥38+M.

For a row, the sum of its distances to the other rows is the sum of all cut sizes, plus 20−2k for every cut of size k containing that row. Any three incident cuts have total size at most 6+M; further cuts contribute nonnegatively. Hence a row incident to three cuts would have distance sum at least (38+M)+60−2(6+M)=86−M≥78, greater than 19·4. This forces every row to have incidence at most two after orienting each cut by its smaller shore. We did not assume a center or classify diameter-four set families.

## The exact incidence obstruction

Draw size-two supports as edges. Their endpoints must have the same parity-circuit signature. The four A labels form one class. The six free labels form another. In the ten-label core, the equal-signature groups have sizes 2, 3, 3, 1, 1; the singleton classes are the anchors 0 and 8. The core therefore offers only seven edges total, namely a pair edge and two triangles. The A class can use at most four edges by its degree-two capacity. If there are a singleton cuts, the free class can use at most floor((12−a)/2) edges.

So at most 17+floor(a/2)≤20 of the 22 cuts have size one or two. On the other hand at most 40 incidences are available in total. With s larger cuts, 44−a+s≤40, hence s≤a−4≤2. Both limits force a=6, exactly two large cuts, all seven core edges, four A edges, three free edges, and both large cuts of size three. All A and free slots are spent, and the two core triangles spend their vertices' slots. The only remaining core labels are the two anchors and the two vertices of the pair edge. On those four labels, each anchor is forced to zero by its independent side-triple parity equation. No size-three support can be added. Contradiction.

## Witness and replay

The 21 supports below use at most two incidences per word. Complement a support if necessary to evaluate a normalized linear XOR at word 0. Each support obeys all four parity circuits; the replay converts supports to actual masks and checks all 190 distances. The full-mask bank gives 16,384 on every pair, so deleting these 21 reads leaves at least 16,380.

```js
const C=[0,1,2,4,8,14,16,32,64,96,128,256,512,1024,1216,2048,4096,8192,16384,16400];
const G=[[2,3],[3,4],[4,5],[5,2],[1],[11],[12],[15],[16],[17],[1,11],[12,15],[16,17],[0,6,7],[18,19],[0,9,18],[10,13],[13,14],[10,14],[7,9],[6,19]];
const circuits=[[2,3,4,5],[7,8,9,0],[10,13,14,8],[6,18,19,0]];
const par=x=>{let z=0;while(x){x&=x-1;z^=1;}return z;};
const unit=Array.from({length:15},(_,k)=>C.indexOf(1<<k));
let masks=[];
for(const s of G){
 const z=+s.includes(0), m=unit.reduce((a,i,j)=>a|((z^+s.includes(i))<<j),0);
 if(C.some((x,i)=>par(x&m)!==(z^+s.includes(i))))throw Error("not physical");
 masks.push(m);
}
if(masks.length!==21||new Set(masks).size!==21||masks.includes(0))throw Error("inventory");
if(C.some((_,i)=>G.reduce((s,g)=>s+g.includes(i),0)>2))throw Error("row capacity");
for(let i=0;i<C.length;i++)for(let j=0;j<i;j++)if(masks.reduce((s,m)=>s+par((C[i]^C[j])&m),0)>4)throw Error("distance");
console.log(masks);
```

The proof uses the marked-circuit decomposition as an incidence budget rather than treating the 20 rows as independent; the headroom argument makes that budget unavoidable even for an uncentered candidate. This is a finite certificate, not an infinite Gilbreath argument.
