# Erdős #7: an eleven-atom secondary mixed floor on the wide leaf

**Proved, restricted to one of the nine two-25 placements.** Suppose the 175 primary is wide. The [previous chart](erdos7_wide_175_must_share_cut_column_erdos_20261210.md) puts it in the same column as 49 and 245. Then the 875 and 1225 primaries must cover at least **11** early atoms jointly, and at least **6** and **4** respectively. After removing these two actual restrictions, 6,292 pairs of visible digit addresses reduce to 25 exact compressed bank signatures in digit order \(u,c,h,d,r\). This is not an exclusion of the wide chart or a solution of [Erdős #7](https://conjectures.io/problems/erdos7-erdos-7).

## Exact cutoff improvement

Use the same digit distribution, weights, clipping and rounding as in the previous chart. Extend the clipped bank by the single stage \(p=401\), keeping the scalar upper bound unchanged. The increment in units of \(10^{-24}\) is \(1318890948203249736\). Thus the total is \(4945133885084224289203/10^{24}\). With the same smooth lower bound \(L(518)\), the remaining gap \(\varepsilon=518t/6125-s-L(518)\) satisfies
\[
  1995/1000 < 6125\varepsilon < 2.
\]
The old total at \(397\) had \(6125\varepsilon>2\). Each separate or joint full smooth bill being refunded is an integer atom count: 7 for 875 and 5 for 1225. Replacing the bills by actual separate or joint hits gives the stated necessary floors. Neither cut can exceed its full bill, and the intersection fixes all five digits, so has at most one atom.

For the increment, use the exact replay in the previous chart with cutoff \(401\) and its column-0 key. Read the last row of the `by` array from `Clip.replay`. To check that row alone, move construction of the network and calculation of its flow inside a conditional `if (pp === capP) { ... break; }`, leaving the weight-map advances for **all** earlier primes unchanged. The earlier \(397\) sum is already certified in the preceding chart. The last replay network has 4685 vertices including source and sink.

## Actual masks for the next replay

The classes below count address pairs on the board, not covers, and are counted before taking digit symmetries. Here \(a,b\) are separate hits and \(i\) is their intersection.

| \(a\) | \(b\) | \(i\) | pairs |
|---:|---:|---:|---:|
| 6 | 5 | 0 | 708 |
| 7 | 4 | 0 | 1320 |
| 7 | 5 | 0 | 3984 |
| 7 | 5 | 1 | 280 |

The 875 address fixes \((r,d,h,c)\); the 1225 address fixes \((r,d,c,u)\). The actual post-cut board, not its union size alone, is the input to the marked-bank compression from the [mixed-mask certificate](erdos7_two_25s_mixed_mask_compression_erdos_20261210.md). The next comparison must refund both full bills in the smooth lower bound, and use the new scalar and marked-bank bounds on each residual signature. The eight narrow placements are separate.

~~~js
const len=1400, dim=[2,5,5,4,7], str=[1,2,10,50,200];
const ds=Array.from({length:len},(_,i)=>str.map((s,j)=>Math.floor(i/s)%dim[j]));
const board=ds.flatMap(([r,d,h,c,u],i)=>
 (r===0?c<2:d===0||d===1&&h!==0)&&
 !(c===0&&(u===0||r===0&&(d===4||u===1)))?[i]:[]);
function addresses(coords){
 const map=new Map();
 for(const i of board){
  const k=coords.map(j=>ds[i][j]).join(",");
  const set=map.get(k)??new Set();set.add(i);map.set(k,set);
 }
 return [...map.values()];
}
function compress(x,j){
 const m=new Uint8Array(len),s=str[j],y=[];
 for(const i of x)m[i-ds[i][j]*s]++;
 for(let i=0;i<len;i++)for(let d=0;d<m[i];d++)y.push(i+d*s);
 return y;
}
function specs(x){
 const out=Array(12).fill(0);
 for(const i of x){
  const [r,d,h,c,u]=ds[i];out[(r?0:d?1:h?2:3)*3+(c?0:u?1:2)]++;
 }
 return out.join(",");
}
const A=addresses([0,1,2,3]),B=addresses([0,1,3,4]);
if(board.length!==518||A.length!==81||B.length!==109)throw Error("board");
const freq={}, keys=new Map();
for(const a of A)for(const b of B){
 const n=[...a].filter(i=>b.has(i)).length;
 if(a.size+b.size-n<11)continue;
 const f=[a.size,b.size,n].join("/");
 freq[f]=(freq[f]??0)+1;
 const x=board.filter(i=>!a.has(i)&&!b.has(i));
 const v=[4,3,2,1].reduce(compress,x),seen=new Set(v),banks=[[],[]];
 for(const i of v)if(!seen.has(i^1))banks[i&1].push(i&~1);
 const key=[specs(compress(v,0)),...banks.map(specs)].join(";");
 keys.set(key,(keys.get(key)??0)+1);
}
if(keys.size!==25||Object.keys(freq).length!==4||
 freq["6/5/0"]!==708||freq["7/4/0"]!==1320||
 freq["7/5/0"]!==3984||freq["7/5/1"]!==280)throw Error("counts");
console.log([...keys]);
~~~
