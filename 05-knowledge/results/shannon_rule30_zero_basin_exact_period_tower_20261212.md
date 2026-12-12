# Rule 30's zero basin has one spatial period tower

For arbitrary periodic labeled rows, the entire backward basin of all-zero on width n depends only on whether 3 divides n and, if so, on v2(n). This is an exact all-depth statement, not about the single seed.

## Why there is only one tower

The reverse local rule acts on a two-bit boundary state (x_i,x_{i+1}), numbered as binary 00,01,10,11:
```
T_0 = [0,2,3,3]
T_1 = [2,0,1,1].
```
If a target has primitive spatial period p and is mixed, its cyclic reverse scan contains a 0 followed by a 1. Start the p-block at that pair. T_1 after T_0 has image of size two, so the entire p-block return has at most two cyclic states. Any periodic predecessor must start at a cyclic state of that return; hence it has period dividing p or 2p. Its primitive period is a multiple of p because forward Rule 30 commutes with shifts, so its primitive period is exactly p or 2p. This gives the needed special case of the [signed return theory](https://github.com/eliottcassidy2000/math/blob/777b0d0a1d64015f6800a9bbeda8270f5e06bcaf/05-knowledge/results/riemann_rule30_necklace_inverses_exact_spatial_period_lifts_20261212.md) by the two-bit map alone.

T_0 has two fixed states and no other cycle, so the all-zero row has exactly the two constant parents. T_1 has one 3-cycle and no other cycle, so the all-one row has the three translates of primitive 001 iff the width is divisible by three; otherwise none. Thus if 3 does not divide n the all-zero basin has size exactly two, and if 3 divides n the only primitive ancestors have periods 1 and 3·2^j, with 0≤j≤v2(n). The same primitive necklace, repeated on any width divisible by its period, has the same first hitting time. A primitive p-necklace contributes exactly p distinct labeled ancestors. These facts prove the stated dependence on width and give an exact scale-by-scale count.

## First arrivals and exact bounded census

| First primitive period | First backward depth | A rotation representative |
|---:|---:|---|
| 3 | 2 | `001` |
| 6 | 4 | `000101` |
| 12 | 10 | `000100101001` |
| 24 | 18 | `000001001000111100100101` |
| 48 | 66 | `000000000111001101000100111111101000010000101001` |
| 96 | 2129 | `000000000001000100001111111001001010000001111100111111111100110011010000000010010001111010000001` |

The period jumps are not close to evenly spaced: the first width-96 witness drops to period 48 after one forward step, stays there for another **2,063** steps before reaching period 24, and first reaches all-zero at depth **2,129**. Along that width-96 forward route, only the outputs at times 1,177,1479,2064,2112,2120,2122,2126,2128,2129 have more than one same-width predecessor.

The entire basin at widths with 3|n and v2(n)≤3 stabilizes as follows:
```
max allowed period   basin size   last occupied depth
3                        8                 3
6                       62                10
12                     242                17
24                   5,378               147
```
A necklace BFS, using at most 192 sites per inverse scan, found no period-192 ancestor through depth **26,416**. A larger primitive period could only be reached via period 192, so the absence is simultaneous for all ring widths up to that depth, including widths far larger than 192. At depth 26,416 there are exactly **40,049,330** labeled ancestors on every width divisible by 96 (counted cumulatively, equivalently in the fiber of the corresponding iterate because zero stays zero). This second calculation stops at a half-million distinct necklaces during the next depth; it is not a claim that the period tower ends at 96.

## Replay

For each mixed necklace of length p, the predecessor routine uses two possible boundary bits and tests consistency. Search on the doubled output if the next period is allowed, or on the original output otherwise. Searching the doubled output already includes every smaller predecessor, so the original branch need not be called twice. Passing to least lexicographic rotation and primitive period is exact since the map commutes with translations. Breadth-first counting of first hits is valid because each row has a unique forward orbit, and the all-zero root is absorbing. The bounded search reproduces direct labeled recursion for periods through 12, as well as exact closure at period 24.

```js
function inv(y){const n=y.length,out=[];for(let a=0;a<2;a++)for(let b=0;b<2;b++){
 if(n===1&&a!==b)continue;const x=Array(n);x[0]=a;x[n-1]=b;
 for(let i=n-1;i>=2;i--)x[i-1]=Number(y[i])^(x[i]|x[(i+1)%n]);
 if((x[0]^(x[1%n]|x[2%n]))!==Number(y[1%n]))continue;
 if((x[n-1]^(x[0]|x[1%n]))!==Number(y[0]))continue;
 out.push(x.join(""));
}return out;}
function period(w){for(let d=1;d<w.length;d++)if(w.length%d===0&&w===w.slice(0,d).repeat(w.length/d))return d;return w.length;}
function go(n,cap,lim){const S=new Set(["0".repeat(n)]);let layer=[...S],hist=[1], first={},by={};
 for(let h=1;h<=cap&&layer.length;h++){const nxt=[];for(const y of layer)for(const x of inv(y))if(!S.has(x)){if(S.size>=lim)return{n,h,first,hist,by,trunc:true};S.add(x);nxt.push(x);const d=period(x);if(!first[d])first[d]=[h,x];by[d]=(by[d]??0)+1;}
 hist.push(S.size);layer=nxt;}
 return {n,first,hist,by,trunc:false};
}
function rot(w){let i=0,j=1,k=0,s=w+w,n=w.length;while(i<n&&j<n&&k<n){const a=s[i+k],b=s[j+k];if(a===b){k++;continue;}if(a>b){i+=k+1;if(i===j)i++;}else{j+=k+1;if(i===j)j++;}k=0;}const h=Math.min(i,j);return s.slice(h,h+n);}
function normal(w){return rot(w.slice(0,period(w)));}
function tower(limit,maxh,cap){
 const seen=new Set(["0"]),first={1:[0,"0"]};let layer=["0"];
 const totals={1:1},depthCounts=[1],out=[];
 for(let h=1;h<=maxh&&layer.length;h++){
  const nxt=[];let by=0;
  for(const y of layer){const p=y.length,pre=y==="1"?(limit>=3?inv("111"):[]):y==="0"?["0","1"]:inv(p*2<=limit?y+y:y);
   for(const z of pre){const x=normal(z);if(seen.has(x))continue;seen.add(x);nxt.push(x);by+=x.length;
       totals[x.length]=(totals[x.length]??0)+x.length;first[x.length]??=[h,x];if(seen.size>=cap)return {h,first,totals,depthCounts,truncated:true};}
  }
  depthCounts.push(by);layer=nxt;
 }
 return {first,totals,depthCounts,lastLayer:layer.length,truncated:false};
}
for(const [k,N,h] of [[3,8,3],[6,62,10],[12,242,17],[24,5378,147]]){
 const r=tower(k,5000,100000);
 if(r.lastLayer||r.depthCounts.length!==h+2||r.depthCounts.reduce((s,x)=>s+x,0)!==N)throw Error("small basin");
}
const r=tower(192,60000,500000);
if(r.first[96]?.[0]!==2129||r.first[192]||r.h!==26417||r.depthCounts.reduce((s,x)=>s+x,0)!==40049330)
 throw Error("large cutoff");
function step(x){return [...x].map((v,i)=>Number(x[(i+x.length-1)%x.length])^(Number(v)|Number(x[(i+1)%x.length]))).join("");}
let x="000000000001000100001111111001001010000001111100111111111100110011010000000010010001111010000001", events=[],drops=[];
for(let t=1;x.includes("1");t++){
 const old=period(x);x=step(x);const d=period(x);
 if(d!==old)drops.push([t,d]);
 if(inv(x).length>1)events.push(t);
}
if(JSON.stringify(drops)!==JSON.stringify([[1,48],[2064,24],[2112,12],[2120,6],[2126,3],[2128,1]])||
events.join()!=="1,177,1479,2064,2112,2120,2122,2126,2128,2129")throw Error("witness");
```
