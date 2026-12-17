# The same 24-flag four-local bank reaches distances seven and eight optimally

The [54-read distance-six bank](https://github.com/eliottcassidy2000/math/blob/a656554cf35aa5cfe2a40a9b4dd999e78e79dc20/research/gilbreath-24-flags-four-local-optimal-distance-six.md) has more slack than its pair-overlap proof shows: every input of weight at least two has total output weight at least **nine**. Its only nonzero codewords below nine are the 24 singleton words of weight six. The finite verifier checks support weights 1 through 8; larger supports are separated by the systematic reads alone.

Add one complete partition into quadruples to get distance seven with **60** total reads, or two to get distance eight with **66** total reads. The two displayed partitions use no previously read check. Each adds one unit for every singleton, and can never reduce the weight for another word. This avoids the need for a sixth or seventh parallel class with no repeated pairs. The lower bound is 24+ceil(24(d−1)/4) because every single flag must occur in at least d−1 extra checks. It matches both constructions. The odd 441-passing-assignment count in the earlier note again forces full distance for the classifier, not only for decoding all messages.

At distance eight the bank handles three errors plus one erasure. This concerns the finite flag readout, not the Gilbreath prime bound.

## Replay

```js
const data=[[0,1,2,3,4,5,6,7,8,9,10,11,12,13,14,15,16,17,18,19,20,21,22,23],[20,10,0,5,18,9,1,14,22,17,15,3,12,11,23,4,2,16,6,21,13,19,8,7],[4,10,19,3,5,16,13,9,17,12,2,20,22,6,0,14,7,21,1,11,15,23,8,18],[22,2,7,18,3,11,13,6,17,0,23,9,20,14,4,8,10,16,15,1,19,5,21,12],[8,1,22,12,18,13,0,4,2,5,15,11,3,16,7,23,9,6,20,19,21,17,10,14]];
const extra=[[1,2,3,4,5,6,7,8,9,10,11,12,13,14,15,16,17,18,19,20,21,22,23,0],[2,3,4,5,6,7,8,9,10,11,12,13,14,15,16,17,18,19,20,21,22,23,0,1]];
function low(data){
const n=24,H=new Int32Array(n);
let t=0;for(const R of data)for(let j=0;j<n;j+=4){for(const a of R.slice(j,j+4))H[a]^=1<<t;t++;}
const count=Array.from({length:9},()=>Array(9).fill(0));
const wt=x=>{let z=0;for(;x;x&=x-1)z++;return z;};
function visit(i,s,y){
 const d=s+wt(y);if(s&&d<=8)count[s][d]++;
 if(s<8)for(;i<n;i++)visit(i+1,s+1,y^H[i]);
}
visit(0,0,0);
if(count.some((r,s)=>r.some((v,d)=>v!==(s===1&&d===6?24:0))))throw Error("low-weight spectrum");
return count;
}
low(data);
const used=new Set();
for(const row of [...data,...extra]){
 if(row.length!==24||new Set(row).size!==24||row.some(i=>i<0||i>=24))throw Error("partition");
 for(let j=0;j<24;j+=4){
 const key=row.slice(j,j+4).sort((a,b)=>a-b).join();
 if(used.has(key))throw Error("repeated check");
 used.add(key);
 }
}
console.log({baseChecks:30,totalDistanceSeven:60,totalDistanceEight:66});
```
