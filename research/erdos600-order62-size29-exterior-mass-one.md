# Largest fiber 29: a competitor can have at most one vertex outside the marked page

This is the next fixed order-62 page-local stratum after the [size-30 closure](https://github.com/eliottcassidy2000/math/blob/b22348a81224148955dcaf12e535776fbb1dbbd2/research/erdos600-order62-size30-all-pages-closed.md). If the maximum fiber is 29 and there are more than 648 edges, some marked page contains at least 61 vertices. This does not close size 29 or the unrestricted problem.

The [simultaneous five-page charge](https://github.com/eliottcassidy2000/math/blob/41f88d25f41d6f6ecd659eb9e8de163cfb9fb21e/research/erdos600-order62-five-page-exterior-charge.md) bounds any instance with all head-pair masses at most 27 by 641. Choose a pair of mass \(t\ge28\). For \(28\le t\le31\), the exterior contribution is at most \(5\lfloor(33-t)^2/4\rfloor\), by the unique-projection charge used in the [size-30 exterior calculation](https://github.com/eliottcassidy2000/math/blob/12417818fd01ea503135ca846c67e99933af2057/research/erdos600-order62-size30-all-exterior-cases-excluded.md). Thus the page itself would have to exceed \(618,628,638,643\), respectively.

Run the common one-axis and mandatory-coverage screens, comparing against each of these altered limits. At \(t=28,29,30\) no record remains after the one-axis screens. At \(t=31\), the only boards surviving those screens are \(13\times18,14\times17,15\times16\), with respectively 137, 1060 and 1786 records. The same named low-hole lean price test rejects every one. It does not require the mixed-link or reserve strengthening in this range.

Use the [shared replay definitions through F](https://github.com/eliottcassidy2000/math/blob/3e303fea6c96feb1a354ef672292cb3fb9628ff1/research/erdos600-order62-size30-minimum-hole-reserve-replay.js) and substitute the driver:

```js

const seen=[];
for(let t=28;t<=31;t++){
 const lim=648-5*Math.floor((33-t)**2/4);
 for(let a=1;a<=t/2;a++){
  const b=t-a,c=29;
  if(local(a,b,c)<=lim)continue;
  records.length=0;anchored(a,b,c,lim);
  const accepted=records.filter(w=>{
   const [a,b,c,x,U,V,E,J]=w;
   return F.every(fn=>fn(w)>lim&&fn([b,a,c,x,V,U,E,J])>lim);
  });
  if(!accepted.length)continue;
  seen.push([a,b,t,accepted.length]);
  if(accepted.some(w=>LPleanPlain(w)[0]>lim))throw Error("live exterior record");
 }
}
if(JSON.stringify(seen)!=="[[13,18,31,137],[14,17,31,1060],[15,16,31,1786]]")throw Error(seen);

```
