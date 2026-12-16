# 166-row crown: a second non-six insertion requires thirteen deletions

In the fixed [166-row mixed exchange problem](https://github.com/eliottcassidy2000/math/blob/dcb645f15b1ad60d648307be182a55de8fb221a9/research/gilbreath-thirteen-wheel-166-bank-mixed-exchange-barriers.md), the exact deletion threshold for introducing two non-six supports is **13**. No three non-six supports can be inserted after deleting at most **15** rows. This counts the non-six supports only; an exchange may also introduce weight-six supports.

For a new support x, write D(x) for its conflicts with the original bank. An inserted compatible family can coexist with all originals outside the union of its D sets, so the size of that union is the exact minimum deletion cost for those insertions. At most fifteen deletions limit new non-six supports to weights five and seven. For compatible unordered pairs the exact census by union size is:

| Deletions | Pairs |
|---:|---:|
| Up to 12 | 0 |
| 13 | 2 |
| 14 | 10 |
| 15 | 109 |

Both 13-deletion pairs are weight seven: (6716,6388) and (6938,6716), given as decimal bit masks. Each member individually conflicts with seven originals, and the two conflict sets intersect in one. Enumerating triangles of the graph of pairs with cost at most fifteen and then pricing the three sets jointly gives no triple below or at fifteen.

Replay (Node.js): pass the downloaded [Brouwer data](https://aeb.win.tue.nl/codes/cwc/d4/a13.4.6.166H) as first argument.

```js
const A=require("node:fs").readFileSync(process.argv[2],"utf8").split(/\r?\n/).map(x=>x.trim()).filter(x=>/^[0-9a-f]+$/i.test(x)).join("").match(/.{4}/g).map(x=>parseInt(x,16));
const pc=new Uint8Array(8192);
for(let i=1;i<8192;i++)pc[i]=pc[i>>1]+(i&1);
const ok=(a,b)=>pc[a&~b]>=2&&pc[b&~a]>=2;
if(A.length!==166||A.some(x=>pc[x]!==6||A.some(y=>x!==y&&!ok(x,y)))||new Set(A).size!==166)throw Error("bank");
const B=[];
for(let x=0;x<8192;x++)if(pc[x]!==6){
 const d=A.flatMap((a,i)=>ok(a,x)?[]:[i]);
 if(d.length<=15) B.push({x,d});
}
if(B.some(b=>pc[b.x]!==5&&pc[b.x]!==7))throw Error("weights");
const edge=B.map(()=>[]),rows=Array.from({length:16},()=>[]);
const union=(...D)=>new Set(D.flat()).size;
for(let i=0;i<B.length;i++)for(let j=0;j<i;j++)if(ok(B[i].x,B[j].x)){
 const s=union(B[i].d,B[j].d);
 if(s<=15){edge[i].push(j);rows[s].push([B[i].x,B[j].x]);}
}
if(String(rows.map(x=>x.length))!==Array(13).fill(0).concat(2,10,109).join())throw Error("pair count");
for(let i=0;i<B.length;i++)for(const j of edge[i])for(const k of edge[j])
 if(ok(B[i].x,B[k].x)&&union(B[i].d,B[j].d,B[k].d)<=15)throw Error("triple");
```

The global thirteen-wheel capacity bracket is unchanged. This is a lower-side constraint inside the disjoint-tile compiler, not a claim about prime gaps.
