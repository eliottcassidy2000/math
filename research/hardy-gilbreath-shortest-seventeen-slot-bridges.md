# The 96 shortest bridges to the isolated optimal-read cube

[Littlewood found that two spare slots suffice](https://github.com/eliottcassidy2000/math/blob/4d8e7c625e631e66548dd3eed061425203b84c34/research/littlewood-gilbreath-optimal-pin-bank-reconfiguration-cubes.md#sharp-buffer-17-slots-suffice) for touring the optimal Gilbreath banks. His [59-bank list and four components](https://github.com/eliottcassidy2000/math/blob/4d8e7c625e631e66548dd3eed061425203b84c34/research/littlewood-gilbreath-optimal-pin-bank-reconfiguration-cubes.md) are the input here. Keep the same 7-wheel, no supplied span, all reads noiseless, and the capacity cap 17. A legal operation adds or removes exactly one read. We count directed routes from the 43-bank side to the isolated 16-bank cube, without counting their reversals again.

**Shortest length six, with 96 routes.** Six endpoint pairs in Littlewood's zero-based B list attain it: (2,28), (5,33), (6,34), (8,40), (9,31), (10,37). Each has 16 shortest routes. In all six, the additions are {25,28,37} and the removals are {27,30,31}. Every shortest route adds twice, removes once, adds once and removes twice. Its choice of the first two additions and first removal is precisely one of
```
add {25,28}, drop 27      add {25,28}, drop 30
add {25,37}, drop 31      add {28,37}, drop 31
```
The first two additions and final two removals may each be ordered either way. Thus a shortest bridge necessarily uses nonminimal checkpoints; its headroom repeats as 15→16→17→16→17→16→15. Compare the [one-prime moves on a positive Pollock shell](https://github.com/eliottcassidy2000/math/blob/1aeb2f08e75eb385049faac779a56c5c8d85f53c/research/hardy-pollock-square-shell-folded-cube-positive-connectivity.md): here intermediate observer sets providing slack repair even a disconnected graph of minimal legal sets.

**Exact certificate.** Every pair across this separation differs at least by three replacements. For length six there is no room for any operation not in the endpoint symmetric difference. Thus enumerate only the six pairs at replacement distance three, and only permutations of their three additions and three removals. Adding a pin cannot invalidate a bank. For a removal, verify the 7-wheel inverse by prefix recursion with the newly selected read set; rejecting on the third surviving tape suffices. Pass Littlewood's B array unchanged to the following replay. No prime adjacency is tested or inferred.

```js
const O=[0,10,12,16,18,28,30,36,40,42,46,52,60,66,72,78,88,96,100,106,112,120,130,138,148,156,166,168,178,186,196,198,208,210,220,228,238,240,250,252,256,262,270,276,280,282,292].map(v=>v/2);
const diff=a=>a.slice(1).map((v,i)=>Math.abs(v-a[i]));const D=a=>diff(diff(diff(a)));const W=D(diff(O)),T=Array.from({length:1296},(_,i)=>D([i/216|0,(i/36|0)%6,(i/6|0)%6,i%6])[0]);

function replay(B) {
 const all=W.map((_,i)=>i), bs=all.map(i=>1n<<BigInt(i));
 const masks=B.map(b=>b.reduce((u,i)=>u|bs[i],0n)), cache=new Map(masks.map(m=>[m,true]));
 const arr=m=>all.filter(i=>m&bs[i]);
 function good(m){
  if(cache.has(m))return cache.get(m);
  const pins=new Set(arr(m));let n=0;
  function f(i,s,x,a,b,c){
   if(n>=3)return;if(i===46){n++;return;}
   for(let j=1;j<=5;j++){
    if(pins.has(i-3)&&T[x*6+j]!==W[i-3])continue;
    const t=s+j,u=a|1<<(t%3),v=b|1<<(t%5),w=c|1<<(t%7);
    if(u!==7&&v!==31&&w!==127)f(i+1,t,(x*6+j)%216,u,v,w);
   }
  }
  f(0,0,0,1,1,1);cache.set(m,n===2);return n===2;
 }
 const cube=new Set(B.flatMap((_,i)=>i>=27&&i<=42?[i]:[])), results=[];
 for(let i=0;i<B.length;i++)if(!cube.has(i))for(const j of cube){
  const a=masks[i],b=masks[j],minus=arr(a&~b),plus=arr(b&~a);
  if(minus.length<3)throw Error("shorter endpoint pair");
  if(minus.length!==3)continue;
  const hits=new Map;let count=0;
  function paths(m,P,N,k,O){
   if(!P.length&&!N.length){
    if(O.map(([s])=>s).join("")!=="++-+--")throw Error("types");
    const x=O.slice(0,2).map(z=>z[1]).sort((x,y)=>x-y).concat(O[2][1]).join();
    hits.set(x,(hits.get(x)||0)+1);count++;return;
   }
   if(k<17)for(const p of P)paths(m|bs[p],P.filter(x=>x!==p),N,k+1,[...O,["+",p]]);
   if(k>15)for(const n of N)if(good(m^bs[n]))paths(m^bs[n],P,N.filter(x=>x!==n),k-1,[...O,["-",n]]);
  }
  paths(a,plus,minus,15,[]);
  if(count!==16||["25,28,27","25,28,30","25,37,31","28,37,31"].some(h=>hits.get(h)!==4))throw Error("count");
  results.push([i,j]);
 }
 if(results.sort().join("|")!==[[2,28],[5,33],[6,34],[8,40],[9,31],[10,37]].sort().join("|"))throw Error("pairs");
}
```
