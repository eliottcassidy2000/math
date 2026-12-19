# Five capped Gilbreath launches cool exactly at depth 164 through 999,983

The [four-launch census](https://github.com/eliottcassidy2000/math/blob/7cbb2228a5f81ccaf6449f992a769abdf12bd052/research/gilbreath-999983-conditioned-renewal-43-depth-saving.md) has exact cooling depth 158 at this genuine old edge. With five arbitrary launches in [0,64], the exact common cooling date is **164**. At depth 163 exactly one stored four-coordinate prefix still has any hot extension, and at 164 no hot extension exists. This concerns the finite capped strip, not all future prime gaps.

## Exact compression

The first four strip coordinates evolve independently of the fifth. For each reachable prefix (a,b,c,d), keep the set of attainable fifth heights. Initially every prefix has the interval [0,64]. Transition that entire fiber by h↦|h−d|, and take exact unions whenever two prefix states meet. This is genuine reachable-state dynamic programming, not independent coordinate interval arithmetic: the feeder d is fixed *within* each fiber.

The absolute difference sends any integer interval to an interval, so the usual case needs only two endpoints. For a noninterval union keep its 65-bit mask, reverting to endpoints once it fills in. The input has 65^5=1,160,290,625 launch vectors but at most 65^4=17,850,625 prefix entries. During this replay the maximum simultaneous number of noninterval masks was 784. Tracking just a hull would be a sound upper bound but not an exact lower witness: already in transition 2→3, prefix `4969518` receives disjoint intervals [0,11] and [14,35] before further unions. Keeping the exceptional masks rules out every such relaxation.

The old prime-derived boundary is binary from depth 19 onward by the cited census. Only its first 400 heights are needed for this exact date. Discard a fully binary state after entering the binary boundary, since every future step preserves it. The compressed method was also checked against direct finite state propagation on 288 smaller cases, with mixed drivers before binary entrance.

```js
function prefix(X,L){const s=new Uint8Array(X+1),P=[];for(let p=2;p<=X;p++)if(!s[p]){if(p>2)P.push(p);for(let j=p*p;j<=X;j+=p)s[j]=1;}const b=new Uint8Array(L);for(let k=1;k<P.length;k++){let h=(P[k]-P[k-1])/2;for(let j=0;j<Math.min(k,L);j++){const a=h;h=Math.abs(h-b[j]);b[j]=a;}}return b}
function exact(B,H=64,k=4,startBinary=19){
const q=H+1,n=q**k,enc=(a,b)=>(1+a)<<7|b;
const pulse=Array.from({length:H+2},(_,a)=>1n<<BigInt(a)),full=(l,u)=>pulse[u+1]-pulse[l];
let a=new Uint16Array(n),na=a.slice(),A=new Uint32Array(n),N=A.slice(),cnt=n,reported=[];
let holes=new Map(),extra=new Map(),peak=0,first=null;
for(let t=0;t<B.length;t++){
 let c=0,g=B[t];
 for(let i=0;i<cnt;i++){
  const ix=t?A[i]:i, w=t?a[ix]:enc(0,H);let x=ix,z=0,f=1,h=g,cold=true;
  for(let j=0;j<k;j++){const v=x%q;x=Math.floor(x/q);const u=Math.abs(h-v);if(u>1)cold=false;z+=u*f;f*=q;h=v;}
  const L=(w>>7)-1,U=w&127, fl=Math.abs(L-h),fu=Math.abs(U-h);
  let l=L<=h&&h<=U?0:Math.min(fl,fu),u=Math.max(fl,fu),bit=holes.get(ix);
  if(bit!==undefined){let bb=0n;l=H+1;u=-1;for(let j=L;j<=U;j++)if(bit&pulse[j]){const v=Math.abs(j-h);bb|=pulse[v];l=Math.min(l,v);u=Math.max(u,v)}bit=bb===full(l,u)?undefined:bb;}
  if(cold&&u<=1&&t>=startBinary)continue;
  const e=na[z];
  if(!e){na[z]=enc(l,u);N[c++]=z;if(bit!==undefined)extra.set(z,bit);}
  else{const p=(e>>7)-1,r=e&127,old=extra.get(z),x=Math.min(p,l),y=Math.max(r,u);
   if(bit!==undefined||old!==undefined||u+1<p||r+1<l){const z2=(old??full(p,r))|(bit??full(l,u));if(z2===full(x,y))extra.delete(z);else {extra.set(z,z2);if(!first)first=[t,ix,z,l,u,p,r];}}
   na[z]=enc(x,y);
  }
 }
 if(t)for(let i=0;i<cnt;i++)a[A[i]]=0;
 [a,na]=[na,a];[A,N]=[N,A];[holes,extra]=[extra,holes];extra.clear();cnt=c;peak=Math.max(peak,holes.size);
 if(t<12||cnt<4)reported.push([t+1,cnt,holes.size]);
 if(!cnt)return {cooled:t+1,peak,first,reported};
}
return {peak,first,reported,cnt};
}
const out=exact(prefix(999983,400));
if(out.cooled!==164||out.peak!==784||JSON.stringify(out.reported.slice(-2))!=="[[163,1,0],[164,0,0]]")throw Error(JSON.stringify(out));
console.log(out);
```
