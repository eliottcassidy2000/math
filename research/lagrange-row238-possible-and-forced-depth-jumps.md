# Possible and forced right-edge heat split at the row-238 jump

On [Gauss’s old-eight-test window](https://github.com/eliottcassidy2000/math/blob/4a45d7801f8d639c7224ac5bb09448b7fb4ce932/research/gauss-gilbreath-row238-eight-prime-zero-delay-jump-window.md) from append 10,655,001 through 10,656,250, record the exact minimum and maximum over all reachable histories at each depth 174–238. A cell is possibly hot when its maximum exceeds 1, forced hot when its minimum exceeds 1. Here are the running depth records (one plus the greatest hot depth already seen) at their jumps.

| Append | Possible | Forced | Actual |
|---:|---:|---:|---:|
| 10655461 | 223 | 223 | 223 |
| 10655462 | 224 | 224 | 224 |
| 10655469 | 225 | 225 | 225 |
| 10655470 | 226 | 226 | 226 |
| 10655493 | 235 | 226 | 235 |
| 10655496 | 236 | 226 | 236 |
| 10655497 | 237 | 226 | 237 |
| 10655498 | 238 | 226 | 238 |

The row-237 right edge is possibly hot at exactly two stops: 10655498 and 10655541. At both, its range is [0,2], both values occur, and row 238 is always 1. The same bands fix parity, so the odd middle value cannot occur. The possible depth record follows all eight actual jumps, but the individual cells force a depth record only of 226. This does not say a single candidate tape achieves 226 over the whole window: the minimizing histories can differ. It also does not extend the window to the entire doubled tape.

For reproduction, start with the [exact onlineTail compiler](https://github.com/eliottcassidy2000/math/blob/a497ce0ffc2f8ec2e7e4c7e1ab45923a3a6978fb/research/shannon-gilbreath-eight-million-globally-optimal-eight-prime-panel.md) and Gauss’s forced restart/collar inputs. Introduce this observer just before the append loop:
```js
let ranges=new Map(),record=[];
function range(id){
 if(id<256)return [id,id];
 if(ranges.has(id))return ranges.get(id);
 let lo=256,hi=-1;
 for(const child of nodes[id][1]){
  const [a,b]=range(child);lo=Math.min(lo,a);hi=Math.max(hi,b);
 }
 const z=[lo,hi];ranges.set(id,z);return z;
}
```
After constructing next on each append, before any singleton merge, record [j+1,tab] where tab has depths 174 through 238 and each entry is [minimum,maximum] across the ranges of s.a[r] for all s in next. Clear ranges whenever node IDs are compacted. The row-237 checksum is:
```js
const x=record.filter(([j,t])=>t[63][1]>1).map(([j,t])=>[j,t[63],t[64]]);
if(JSON.stringify(x)!=="[[10655498,[0,2],[1,1]],[10655541,[0,2],[1,1]]]")
 throw Error("tip spectrum");
```
The observed compiler totals equal Gauss’s 461958 diagonal reads, 21103 distinct nontrivial pairs, peak 11. The observer neither prunes histories nor reads uncoarsened gaps; a separate literal replay gives the actual column.
