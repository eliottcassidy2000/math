# Nine mod-four seams are necessary on five labels, even for binary decoders

The [nine rooted seams](https://github.com/eliottcassidy2000/math/commit/c1cd8ed93262121b51740a1fac1614615fbd63d5) generate the integral seam lattice. The minimum among **all** fixed seam banks to recover the full mod-four report on a five-label binary tournament is also **nine**, even without requiring lattice generation. There are exactly 2,520 optimal banks of size nine. The best eight-read bank gives 992 reports, rather than the full [1,008 reports](https://github.com/eliottcassidy2000/math/commit/662e7733223ab1826bb4468fe26d71473f6a6e08).

The certificate exhausts all 2^15 query subsets and all 2^10 labeled binary tournaments. First encode the full report as a 30-bit integer, two bits per seam, then mask and count distinct projected integers. A projected report is determined by the full report. Therefore its induced partition is coarser, so equality of report counts is necessary and sufficient for equality of the partitions. This evaluates the actual nonlinear decoders, not just a matrix rank. For width eight the best bank in the enumeration has integer mask 751; one optimal nine-mask is 767.

The result concerns noiseless, distinct, fixed mod-four reads; it does not claim nine is minimal adaptively or for every n. The subsequent exact-integer query for a converse pair is a different read and is not included in the budget.

```js
const n=5,edges=[];
for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)edges.push([i,j]);
const masks=[];
for(let i=0;i<edges.length;i++)for(let j=i+1;j<edges.length;j++){
 const [a,b]=edges[i],[c,d]=edges[j];if(a===c||a===d||b===c||b===d)continue;
 masks.push([a,b].flatMap(x=>[c,d].map(y=>edges.findIndex(([v,w])=>v===Math.min(x,y)&&w===Math.max(x,y)))));
}
const full=Array.from({length:1024},(_,x)=>masks.reduce((v,S,j)=>v|((S.reduce((a,i)=>a+(x>>i&1),0)&3)<<(2*j)),0));
const by=Array.from({length:16},()=>({banks:0,max:0,good:0,first:-1}));
for(let q=0;q<1<<15;q++){let c=0,m=0;for(let i=0;i<15;i++)if(q>>i&1){m|=3<<(2*i);c++}let b=by[c];b.banks++;let z=new Set(full.map(x=>x&m)).size;if(z>b.max){b.max=z;b.first=q}if(z===1008)b.good++;}
console.log(by);
```
