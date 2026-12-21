> **Correction:** The matching-based widths 266 and 325 and the derived matching comparisons below are withdrawn. The exact independent replay gives 171 for the individual caps, 236 for the span, and 243 for the outer box at this edge. See [proof and replay](https://github.com/eliottcassidy2000/math/blob/main/research/weil-gilbreath-three-gap-exact-span-and-two-guard-frontier.md).

# Replacing the three caps by one span at the sharp two-million prefix

At prime 20,831,299 the next three actual half-gaps are (12,105,12), with total 129. The [three-append hybrid test](https://github.com/eliottcassidy2000/math/blob/fff0b2c3c161e686721b50d999d844f707db1f2d/research/weil-gilbreath-three-append-skip-matching-and-joint-rails.md) needs 266 old entries for that rectangular box, the width maximum in the [two-million panel](https://github.com/eliottcassidy2000/math/blob/ab631226476ecfc0c64d11d52c063f2abd097745/research/weil-gilbreath-three-append-two-million-replay.js).

Following the [eight-gap span approach](https://github.com/eliottcassidy2000/math/blob/3cab4f2bbae1d2435e204d6427bec0353951cd27/research/gilbreath-eight-gap-single-span-simplex-three-prime-wheel.md), discard the interior endpoints and supply only the final span of 129. Every positive triple of total at most 129 is safe at this prefix: 325 old entries certify the larger uniform box [1,127]^3. With 266 old entries the same uniform-box relaxation pays spans only up to 107. Partitioning the span simplex by the first gap, and giving each slice the individually tight caps for the other two, does not improve the 325 on this test. This identifies a limit of the suffix bound, not of the underlying safe set. The three-gap replay certifies the actual old tail binary beyond depth 161; the stand-alone local arithmetic below rebuilds the inspected part from the last 415 gaps.

```js
const p=20831299,seq=[];
function prime(x){
 if(x<2||x%2===0)return x===2;
 for(let d=3;d*d<=x;d+=2)if(x%d===0)return false;
 return true;
}
for(let x=p-7000;x<=p+270;x++)if(prime(x))seq.push(x);
const j=seq.indexOf(p),e=[];
for(let i=1;i<=j;i++){
 let h=(seq[i]-seq[i-1])/2;
 for(let k=0;k<e.length;k++){const a=e[k];e[k]=h;h=Math.abs(a-h);}
 e.push(h);
}
const S=(seq[j+3]-p)/2;
function box(w,l,r,B,C){
 const M=new Int32Array(w+4),K=M.slice(),O=M.slice(),N=M.slice();
 N[w]=N[w+1]=1;
 for(let i=w-1;i>=0;i--){
  M[i]=Math.max(M[i+1],e[i]+M[i+2]);K[i]=Math.max(K[i+2],e[i]+K[i+4]);
  N[i]=1+N[i+2];O[i]=(e[i]&1)?N[i+2]-O[i+2]:O[i+2];
 }
 const L=i=>Math.max(K[i]+K[i+1],Math.min(O[i],N[i]-O[i])+Math.min(O[i+1],N[i+1]-O[i+1]));
 if(B>1+M[0]||C>1+L(0))return false;
 for(let i=0;i<w;i++){
  if(e[i]>1+M[i+2]||r>1+L(i+2))return false;
  const v=e[i],t=Math.max(0,l-v,v-r);r=Math.max(Math.abs(v-r),Math.abs(v-l));l=t;
 }
 return r<=1;
}
function minw(block,span){
 for(let w=161;w<e.length;w++){
  let ok=true;
  for(let a=1;a<=span-2;a+=block)
   if(!box(w,a,Math.min(span-2,a+block-1),span-a-1,span-a-1)){ok=false;break;}
  if(ok)return w;
 }
}
let a=3;while(box(266,1,a-2,a-2,a-2))a++;
const result=[j,S,minw(S,S),minw(4,S),minw(1,S),a-1];
if(result.join()!=="415,129,325,325,325,107")throw Error(result);
console.log(result);
```
