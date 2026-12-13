# Smallest induced square-sum K₂,₃ in each prescribed rank order

The [three-factor-window theorem](https://github.com/eliottcassidy2000/math/blob/c4d147477fa9d7df381505aef726bfdac06e6624/research/gauss_ordered_rainbow_square_sum_bicliques_20261213.md) gives arbitrary orders asymptotically. Here the five-tiling rerooting graph's smallest case is exact. A rank type (i,j,k) counts leaves before the first hub, between the hubs, and after the second. Within a type, named leaves can be assigned in their prescribed order without changing the graph. No rainbow or margin beyond inducedness is required in the following finite cap.

| Rank type | Smallest cap | Hub pair | Three leaves |
|:---|---:|:---|:---|
|003|2109|7, 391|393, 834, 2109|
|012|528|1, 97|3, 99, 528|
|021|99|1, 97|3, 24, 99|
|030|193|1, 193|3, 63, 168|
|102|673|3, 168|1, 193, 673|
|111|233|23, 167|2, 58, 233|
|120|99|3, 99|1, 22, 97|
|201|898|63, 783|1, 58, 898|
|210|661|181, 661|15, 180, 495|
|300|4129|2113, 4129|96, 912, 2112|

So the cap rises from **99** for some order to **4,129** for every order; the worst places both hubs above all leaves. The finite gap does not contradict an unchanged leading logarithmic constant. Proof of exhaustiveness: enumerate all possible positive root pairs with squares differing by the hub difference, then every nonadjacent hub pair, then every independent triple of its common neighbors. Any possible graph with cap lower than a tabulated witness is included in the sweep through 5,000.

```js

function sweep(N){
const limit=2*N-1,M=Math.floor(Math.sqrt(limit)),pairs=Array.from({length:N},()=>[]);
const sq=new Uint8Array(2*N+1);
for(let v=1;v<=M;v++){const vv=v*v;sq[vv]=1;for(let u=2;u<v;u++){const d=vv-u*u;if(d<N)pairs[d].push(u*u);}}
const best={}, W={};let good=0;
for(let d=1;d<N;d++){const s=pairs[d];if(s.length<3)continue;
 for(let a=1,b=a+d;b<=N;a++,b++){
  if(sq[a+b])continue;
  const z=s.map(x=>x-a).filter(c=>0<c&&c<=N&&c!==a&&c!==b);
  if(z.length<3)continue;good++;
  const chosen=[];
  function search(j,dep){
   if(dep+z.length-j<3)return;
   for(let i=j;i<z.length;i++){
    const w=z[i];
    if(dep+1+(z.length-i-1)<3)break;
    if(chosen.some(x=>sq[x+w]))continue;
    chosen.push(w);
    const n=Math.max(b,w),k=dep+1;
    if(k===3){const n0=chosen.filter(t=>t<a).length,n1=chosen.filter(t=>t>a&&t<b).length;const key=""+n0+n1+(3-n0-n1);if((best[key]??N+1)>n){best[key]=n;W[key]=[a,b,...chosen];}}else search(i+1,k);chosen.pop();
   }
  }
  search(0,0);
 }
}
return {good,best,W};
}
const R=sweep(5000);
const K=Object.keys(R.best).sort();
if(R.good!==132666||K.map(k=>k+':'+R.best[k]).join()!=="003:2109,012:528,021:99,030:193,102:673,111:233,120:99,201:898,210:661,300:4129")throw Error("rank-order cap");
console.log(R);

```