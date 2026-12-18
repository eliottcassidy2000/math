# Named 31-site reserve: exact scope of the scalar and pair-closure filters at 137

At 137 progressions there would be 18 mixed triangles. Retain the [mod-33 local transfer and the separate mod-11 zero totals](./heraclitus-named-steiner-143-excluded-by-eight-middle-clock-orbits.md), then enforce [pairwise signed displacement closure](./riemann-named-31-reserve-143-pair-displacement-filter.md) on the singleton sets in their actual clock units 1,3,5. The following table is the resulting inventory census. None of these rows is asserted to have a physical placement. Counts are per cyclic orientation (three possible placements on the named physical clocks), not numbers of translated systems.

|Mixed counts|Progressions|Signature inventories|
|---|---|---:|
|0,10,8|49,45,43|1120|
|0,13,5|50,43,44|185|
|3,4,11|46,48,43|3075|
|3,7,8|47,46,44|6450|
|3,10,5|48,44,45|4095|
|4,5,9|46,47,44|3575|
|4,8,6|47,45,45|4500|
|5,6,7|46,46,45|6600|

In particular (3,4,11) has the same eight physical middle-clock prefixes as the earlier (3,4,5) and (3,4,8) profiles, not merely the same formal charge template.

```js
const W=[1,-2,4,-8,16], U=[1,3,5], co=[5,20,-10], mod=(n,p)=>(n%p+p)%p, K=18;
function inv(k,c){
 let out=[];
 function rec(v){
  if(v.length<k){for(let x=v.at(-1)??0;x<5;x++)rec([...v,x]);return;}
  const M=mod(v.reduce((t,i)=>t+W[i],0),33);if(M%11)return;
  let s=new Set([0]);for(let i of v){const a=mod(U[(c+1)%3]*2**i,31);
    s=new Set([...s].flatMap(t=>[mod(t+a,31),mod(t-a,31)]));}
  let mask=0n;for(let x of s)mask|=1n<<BigInt(x);out.push([M,mask]);
 }
 rec([]);return out;
}
const tab=Array.from({length:3},(_,c)=>Array.from({length:K+1},(_,k)=>inv(k,c)));
for(let a=0;a<=K;a++)for(let b=0;b<=K-a;b++){
 const z=K-a-b,A=[a,b,z],P=A.map((x,i)=>(155-2*x-A[(i+2)%3])/3);
 if(a!==Math.min(...A)||P.some(v=>!Number.isInteger(v)||v>50)||A.some(v=>v===1||v===2))continue;
 let good=0;
 for(const x of tab[0][a])for(const y of tab[1][b]){
  if(!(x[1]&y[1])||mod(co[1]*y[0]+x[0],33)!==11)continue;
  for(const z of tab[2][K-a-b])if((x[1]&z[1])&&(y[1]&z[1])&&
    mod(co[0]*x[0]+z[0],33)===11&&mod(co[2]*z[0]+y[0],33)===11) good++;
 }
 if(good)console.log(A,P,good);
}
```
