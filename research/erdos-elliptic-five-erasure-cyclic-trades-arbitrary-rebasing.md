# Rebasing does not rescue any two-for-one cyclic trade at five erasures

Starting with any of [Hardy's twelve cyclic 27-lane banks](https://github.com/eliottcassidy2000/math/blob/857b1ab72aa145ddc8904932042fdaf51f3dbecb/research/hardy-elliptic-four-five-erasure-transitive-twenty-seven.md), delete any two lanes and insert one nonzero lane not otherwise retained. Even with a completely fresh named basis, the eligible vectors span at most **four** dimensions, against nine needed. This strengthens [Heraclitus's fixed-name test](https://github.com/eliottcassidy2000/math/blob/5adb26a4fe83693e22c07ca4a6201dbd5d5d7ead/research/heraclitus-elliptic-five-erasure-no-25-lane-gram-rank.md) on precisely the same source banks. It does not exclude unrelated 26-lane designs. This is the five-erasure finite trace model, not BSD.

The twelve banks form two orbits of six under multiplying the indices of their nine names by a unit modulo 9. Representatives have cyclic seed triples (3,11,37) and (3,11,41). The first orbit reaches rank at most three; the second reaches four in exactly nine trades per source, hence 54 trades across all twelve. For (3,11,41), delete masks 11 and 41 and insert 153: the four eligible coefficient masks are 1,2,8,32. Histogram for a single source in each orbit:

| Seeds | Rank 0 | Rank 1 | Rank 2 | Rank 3 | Rank 4 |
|---|---:|---:|---:|---:|---:|
| 3,11,37 | 81225 | 70983 | 16470 | 1908 | 0 |
| 3,11,41 | 82071 | 72855 | 14121 | 1530 | 9 |

## Test every possible name, not just the old nine

For a prospective row with coefficient vector u, its support on the old 27 coordinates is W[u]. For each w other than 0,u, the distances to test are the weights of W[w] outside W[u]. To test a trade, subtract the contribution of the two deleted coordinates. Distances at most four cannot be repaired by one coordinate. Every remaining distance-five test requires the new coordinate to read zero on u and one on w. Distances at least six are safe. Before deletion, distances eight or more can be omitted because both deletions together remove at most two. We need only one representative of w,w+u: their outside bits agree on all coordinates where u vanishes, including any new coordinate.

The [weight-profile bound](https://github.com/eliottcassidy2000/math/blob/5adb26a4fe83693e22c07ca4a6201dbd5d5d7ead/research/heraclitus-elliptic-five-erasure-no-25-lane-gram-rank.md) restricts a final named row to weights seven through nine. It therefore has original weight six through eleven, because the trade adds at most one and deletes at most two. The exact eligible-span test is the same change-of-basis distinction as in the [Golay puncture ledger](https://github.com/eliottcassidy2000/math/blob/92ff8f3d24317d064f882498ebc0f50b7c9889c6/research/euler-elliptic-three-erasures-golay-puncture-hyperplane.md).

```js
function trades(banks){
const pop=x=>{x-=(x>>>1)&0x55555555;x=(x&0x33333333)+((x>>>2)&0x33333333);return (((x+(x>>>4))&0x0f0f0f0f)*0x01010101)>>>24;};
const parity=Uint8Array.from({length:512},(_,x)=>pop(x)&1);
const res=[];
for(const L of banks){
 const W=Int32Array.from({length:512},(_,u)=>L.reduce((m,c,i)=>m|(parity[u&c]<<i),0));
 const options=[];
 for(let u=1;u<512;u++){
  const h=pop(W[u]);if(h<6||h>11)continue;
  const q=[];let ok=true;
  for(let w=1;w<512;w++)if(w<(w^u)){
   const mask=W[w]&~W[u], d=pop(mask);
   if(d<5){ok=false;break;}
   if(d<=7)q.push([w,mask,d]);
  }
  if(ok)options.push([u,h,q]);
 }
 const hist=Array(10).fill(0), ph=Array(10).fill(0);let best=null;
 for(let i=0;i<27;i++)for(let j=i+1;j<27;j++){
  const del=(1<<i)|(1<<j), retained=new Set(L.filter((_,k)=>k!==i&&k!==j));
  const basis=new Uint16Array(512*9), ranks=new Uint8Array(512);
  for(const [u,h,q] of options){
   const h0=h-pop(W[u]&del);if(h0<6||h0>9)continue;
   let ok=true, tight=[];
   for(const [w,mask,d] of q){const v=d-pop(mask&del);if(v<5){ok=false;break;}if(v===5)tight.push(w);}
   if(!ok)continue;
   xloop:for(let x=1;x<512;x++){
    if(retained.has(x))continue;
    const bit=parity[u&x], wt=h0+bit;
    if(wt<7||wt>9|| (bit&&tight.length))continue;
    for(let w of tight)if(!parity[w&x])continue xloop;
    let z=u;while(z){const k=9*x+31-Math.clz32(z);if(basis[k])z^=basis[k];else{basis[k]=z;ranks[x]++;break;}}
   }
  }
  let m=0;for(let x=1;x<512;x++)if(!retained.has(x)){
   const r=ranks[x];hist[r]++;if(!best||r>best.r)best={i,j,x,r};
   if(r>m)m=r;
  }
  ph[m]++;
 }
 res.push({hist,ph,best,options:options.length});
}
return res;
}
const seeds=[[3,11,37],[3,11,41]];
const orb=x=>Array.from({length:9},(_,i)=>((x<<i)|(x>>(9-i)))&511);
const L=seeds.map(A=>A.flatMap(orb));
const r=trades(L);
if(String(r[0].hist)!=="81225,70983,16470,1908,0,0,0,0,0,0"||
   String(r[1].hist)!=="82071,72855,14121,1530,9,0,0,0,0,0")throw Error("trade histogram");
const classes=L.map(R=>[1,2,4,5,7,8].map(a=>R.map(x=>{
 let y=0;for(let i=0;i<9;i++)if(x>>i&1)y|=1<<((a*i)%9);return y;
}).sort((x,y)=>x-y).join(",")));
if(new Set(classes.flat()).size!==12)throw Error("source orbit");
console.log(r);
```
