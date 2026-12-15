# Single-column selectors at radix 32768

Applying the [single-column theorem](https://github.com/eliottcassidy2000/math/blob/b0cd51cc6d0850a02c97f8fd9b40a00ff2d74b13/research/gilbreath-single-column-selector-early-straight-and-bent-tolls.md), all 32768 ages pass in all 32768 physical phases by depth **1,011,490**. Thus a straight route through the entire terminal triangle of any hypothetical later first failure must pay **32,766** units of integer height. It cannot start in the first 1,572,864 half-gaps, whose maximum is **105**. Separately, the named moving-pulse support bound rules out the first **485** positions counted from either edge for a three-unit-loss origin (distance at least 485). These are conditional restrictions on the route/origin, not a bound on all raw prime gaps or an exclusion of every first failure.

```js
const receipt=(()=>{
function onset(L,blocks=48) {
 const N=L*blocks,X=Math.ceil((N+2)*(Math.log(N+2)+Math.log(Math.log(N+2))+2));
 const m=new Uint32Array((X>>>6)+1),bits=new Uint32Array((N>>>5)+1);
 for(let p=3;p*p<=X;p+=2)if(!(m[p>>6]&(1<<((p>>1)&31))))for(let u=p*p;u<=X;u+=2*p)m[u>>6]|=1<<((u>>1)&31);
 let prev=3,k=0,maxHalf=0,record=[];
 for(let p=5;p<=X&&k<N;p+=2)if(!(m[p>>6]&(1<<((p>>1)&31)))){const h=(p-prev)>>1;if(h>maxHalf){maxHalf=h;record=[h,prev,p,k+1];}if(h&1)bits[k>>5]|=1<<(k&31);k++;prev=p;}
 if(k!==N)throw Error("short prime tape");
 const W=L>>>5,seen=new Uint32Array(W);let best=[0,0,0];
 for(let e=0;e<L;e++){
  seen.fill(0);let left=W;const lim=N-e;
  for(let i=0;i<Math.ceil(lim/32);i++){
   const j=i&(W-1),z=seen[j];if(z===0xffffffff)continue;
   let v=bits[i];if(32*i+32>lim)v&=0xffffffff>>>(32-(lim-32*i));
   const up=(z|v)>>>0;
   if(up===0xffffffff&&! --left){
    const pos=32*i+31-Math.clz32((~z)&v),D=pos+e+1;
    if(D>best[0])best=[D,e,pos];
    break;
   }
   seen[j]=up;
  }
  if(left)throw [L,e,left];
  for(let i=0;i<Math.ceil((lim-1)/32);i++)bits[i]^=(bits[i]>>>1)|(bits[i+1]<<31);
 }
 return [L,N,prev,best,record];
}
return onset(32768,48);

})();
if(JSON.stringify(receipt)!=="[32768,1572864,25117241,[1011490,16842,994647],[105,20831323,20831533,1319944]]")throw receipt;
let A=0;
for(let w=0;;w++){
 let z=w,g=1;for(;z;z&=z-1)g*=2;A+=g;
 if(2*A+3*2**Math.floor(Math.log2(w+2))>=32768){
  if(w!==485)throw w;
  console.log(receipt,w);break;
 }
}
```
