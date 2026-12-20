# An input-cone gateway buys eight additional unread prime-gap tests

Take [Parmenides's 81,920-half-gap reset](https://github.com/eliottcassidy2000/abstract-structures/blob/21d16465ec407b1aca476cb454ed9bda65a4f380/abstract-concepts/gilbreath-streaming-reset-81920-checkpoint.md) at depth 29,024, ending at prime 1,047,131. Under the same coarse colors there are 64,912 independently widened slots. [Shannon's 210-append common frontier](https://github.com/eliottcassidy2000/math/blob/d75dec5e35de0a5e8d39d27cd0dba52ac7d8757a/research/shannon-gilbreath-dual-pascal-syndrome-and-unread-bursts-81920.md) uses a global height charge for each arrival.

A lower-cost sufficient charge uses **only the actual input cone of the gate**, and at an even gate only one raw-index parity. With this change the 81,920-gap reset handles **218 unread half-gaps, each at most 48, and then one up to 39,271**. This includes the same 218 guarantee for cap 32. It protects each new leading 1 for every completion of the starting colors and all values of the new gaps within cap. There is no requirement that the new gaps actually be prime-derived, and no unbounded renewal claim.

## Local gate rule

Suppose the old right diagonal is certified binary from depth r, and an appended value lies in [0,C]. Pick a gateway g≥r. The height at new depth g is bounded by the largest upper cap of its g+1 raw parents, independently of prefix maxima outside that cone. If g is even, the bound needs only raw inputs whose right-ending index has the new input's parity. This follows by iterating D²(a,b,c)≤max(a,c), and holds for the actual height, whether or not a coarse procedure gives a sharper explicit bound. At odd depth we take the maximum over both classes. Previously unread parents still cost C. The gate cap is thus just the maximum of C and one or two coarse suffix maxima of the marked raw tape.

From g onward the old drivers are all binary, so count enough ones to pay the gate cap minus one. Find the first guaranteed payment in the driver interval with the [exact Pascal scan](https://github.com/eliottcassidy2000/math/blob/5db47ac04e3f40b427d3629f8c74073552e7f87e/research/gauss-gilbreath-pascal-scan-unmarked-append-certificate.md). Take the smaller new frontier furnished by g=r or g=r+1. At the end of the burst retain the **global** upper cap for pulling the safe interval backwards. This is important: the final pullback crosses the earlier, potentially hotter head and may not use the localized gate charge in its place. In the displayed 218-append case the final certified frontier is 81,706 and its suffix has at least 91 ones. The final append bound is one plus the minimum total parity count.

For comparison, optimizing the older global-height common-frontier method at fixed burst lengths gives this tradeoff (maximal cap **for that sufficient test**, not for the real process):
```
burst length   common cap     extra final cap
16             1498           40484
32              742           40338
64              343           40056
128             140           39694
192              70           39320
```
Global height already agrees with the local method when the unread cap is large enough to dominate the raw prefix. These tables expose the room left by the reset; they do not establish that actual prime gaps renew it indefinitely.

## Replay

```js
(()=>{
function encode(N){const P=[],F=new Uint8Array(Math.ceil(2*N*Math.log(2*N)));for(let p=2;p<F.length&&P.length<N+2;p++)if(!F[p]){P.push(p);for(let z=p*p;z<F.length;z+=p)F[z]=1}
let A=new Uint8Array(N),cap=new Uint8Array(N),M=0;for(let i=0;i<N;i++){const g=(P[i+2]-P[i+1])/2;A[N-1-i]=g&1;cap[i]=g<3?g:3+4*Math.floor((g-3)/4)+((g-3)&1)+2;M=Math.max(M,cap[i])}
for(let h=1;h<N;h*=2)for(let i=0;i<N;i++)if(i&h)A[i]^=A[i^h];return [A,M,P.at(-1),cap]}
function price(c0,c1,j){for(let n=c0.length;n>1;n>>=1){const h=n>>1;
if(j<=h){for(let k=0;k<h;k++){c0[k]+=c0[k+h];c1[k]+=c1[k+h]}}
else {j-=h;for(let k=0;k<h;k++){const a=c0[k],b=c1[k],c=c0[k+h],d=c1[k+h];c0[k]=Math.min(a+c,b+d);c1[k]=Math.min(a+d,b+c)}}}
return j?Math.min(c0[0],c1[0]):c0[0]}
function reading(v,j){let P=1;while(P<j)P*=2;const PS=new Uint32Array(v.length+P);
for(let i=0;i<v.length;i++)PS[i+P]=PS[i]+v[i];
return (L,H)=>{const a=new Uint32Array(P),b=new Uint32Array(P);for(let i=0;i<P&&L+i<H;i++){const start=L+i,c=Math.ceil((H-start)/P),ones=PS[start+c*P]-PS[start];a[start%P]=ones;b[start%P]=c-ones;}
return price(a,b,j)}}
function localBudget(N,r,C,tMax){
let [v,M,p,c]=encode(N),last=0,rec=[];
const tails=[new Uint8Array(N+1),new Uint8Array(N+1)];
for(let par=0;par<2;par++)for(let i=N-1;i>=0;i--)tails[par][i]=Math.max(tails[par][i+1],(i&1)===par?c[i]:0)
const global=Math.max(M,C);
for(let j=0;j<=tMax;j++){let read=reading(v,j),S=read(r,v.length),T=read(0,v.length);
if(S+1>=global){last=j;rec.push([j,r,S,1+T]);}
if(j===tMax)break;
let best=Infinity;
for(let q=r;q<=Math.min(r+1,v.length);q++){
  const start=Math.max(0,v.length-q),par=v.length&1,cap=Math.max(C,tails[par][Math.min(start,N)],q%2?tails[par^1][Math.min(start,N)]:0);
  if(read(q,v.length)<cap-1)continue;
  let lo=q,hi=v.length;while(lo<hi){let mid=(lo+hi)>>1;if(read(q,mid)>=cap-1)hi=mid;else lo=mid+1;}
  best=Math.min(lo,best);
}
if(!Number.isFinite(best))break;r=best;
const x=new Uint8Array(v.length+1);for(let i=0;i<v.length;i++)x[i+1]=x[i]^v[i];v=x;
}
return {N,C,p,last,early:rec.slice(0,3),tail:rec.slice(-2)}
}
for(const c of [32,48]){
const s=localBudget(81920,29024,c,512);
if(s.last!==218||String(s.tail.at(-1))!=="218,81706,91,39271")throw Error(JSON.stringify(s));
console.log(s);
}
})();
```
