# Fixed overprice witnesses cannot complete: a raw physical coverage-budget exclusion

2026-12-26. The [eight- and nine-name degree-two overprice witnesses](https://github.com/eliottcassidy2000/each-problem/commit/985e7d922b792b47d4ead60222c81d599c018fc5) (with [row erratum](https://github.com/eliottcassidy2000/each-problem/commit/3cff7ec2bbad5f36ff810161a3a83b00eb42f373)) are valid harmonic and edge-disjoint matching examples. They cannot complete to a twelve-menu cut cover with those *literal matchings*, regardless of residual forest types or permitted repeat names. This does not exclude the same named support charts with different matchings.

On 12 sites, a balanced folded cut fails a three-edge forest menu if endpoints of every edge are on the same side. The number is half the coefficient of t^6 of a product (1+t^c) over the connected component sizes c, isolated sites included. For support size6 the sizes are 2,2,2 and six isolates, giving 46. For size5 they are 3,2 and seven isolates, giving 42; for size4 a tree plus eight isolates gives 28. Thus every residual three-edge forest can cover at most 46 folded cuts, even without any disjointness, multiplicity or harmonic constraint.

The displayed eight matchings jointly cover 270 of 462 cuts (192 uncovered), whereas four further forests can cover at most 184. The displayed nine cover 319 (143 uncovered), whereas three further forests can cover at most 138. Both are impossible even on this deliberately relaxed upper bound.

A stronger exact one-step bound uses their remaining edge bank. For each k=4,5,6 enumerate all three-edge menus avoiding the assigned edges; disallow new folded names at k=6, since the stipulated charts have exactly eight or nine. Compute maximum *new* cuts relative to the initial union. For eight the respective candidate counts are 2065,5985,61 and max new cuts 19,28,25; for nine 1849,4803,66 and max 16,27,20. Consequently even the sum of individual max gains gives only 112 or81, far short of192 or143. This uses a fixed partial bank, not all possible assignments of a support chart.

## Exact replay

```js
const banks=[
[[0,2,4,5,6,8],[0,4,2,5,6,9],[0,5,2,4,8,9],[0,1,2,7,5,10],[0,7,1,5,4,10],[0,3,2,11,4,7],[0,6,3,8,9,11],[0,10,2,3,4,11]],
[[0,1,2,4,6,10],[0,2,3,6,4,10],[0,4,2,6,5,10],[0,7,4,8,9,10],[0,6,2,7,8,11],[0,9,2,11,6,7],[0,8,2,9,6,11],[0,10,4,11,7,8],[0,11,4,9,7,10]]];
const pc=x=>{let c=0;while(x){x&=x-1;c++}return c},
pB=x=>{let c=0;while(x){x&=x-1n;c++}return c},
fold=x=>x&1?x:4095^x,cuts=Array.from({length:2048},(_,i)=>2*i+1).filter(x=>pc(x)===6),
ALL=(1n<<462n)-1n;
let edges=Array.from({length:12},()=>[]),E=[];
for(let i=0;i<12;i++)for(let j=i+1;j<12;j++){
 edges[i][j]=edges[j][i]=E.length;
 E.push({s:1<<i|1<<j,z:cuts.reduce((s,x,k)=>((x>>i&1)===(x>>j&1))?s|1n<<BigInt(k):s,0n)})
}
for(let bank of banks){
 let used=0n,covered=0n,names=new Set();
 for(let a of bank){
  let z=ALL;
  for(let i=0;i<6;i+=2){let e=edges[a[i]][a[i+1]],b=1n<<BigInt(e);if(used&b)throw Error("duplicate");used|=b;z&=E[e].z}
  covered|=z;names.add(fold(a.reduce((s,v)=>s|1<<v,0)))
 }
 let uncovered=ALL&~covered,max=[0,0,0],counts=[0,0,0];
 for(let i=0;i<66;i++)if(!(used>>BigInt(i)&1n))
 for(let j=i+1;j<66;j++)if(!(used>>BigInt(j)&1n))
 for(let k=j+1;k<66;k++)if(!(used>>BigInt(k)&1n)){
  let s=E[i].s|E[j].s|E[k].s,t=pc(s);
  if(t<4||(t===6&&!names.has(fold(s))))continue;
  let n=pB(E[i].z&E[j].z&E[k].z&uncovered);
  counts[t-4]++; max[t-4]=Math.max(max[t-4],n);
 }
 let expected=bank.length===8?[192,19,28,25,2065,5985,61]:[143,16,27,20,1849,4803,66];
 if([pB(uncovered),...max,...counts].join()!==expected.join())throw Error("replay");
 console.log(bank.length,pB(uncovered),max,counts);
}
```

This is the same physical-union rather than scalar-price distinction as the [seven-name physical exclusion](https://github.com/eliottcassidy2000/each-problem/commit/4bd18fb27045f5e6b321128945d613245897ea9d). The [eight-name saturation four-cycle](https://github.com/eliottcassidy2000/math/commit/131493808a06b22dea34c9de1df84bd68aad82cc) rules out the weak-price corner by a different, purely structural mechanism. Future test: maximize initial union over all physical matching choices on the fixed degree-two support charts, using the threshold 462−46(12−A) as a cheap necessary cut. Unrestricted #151 remains open.