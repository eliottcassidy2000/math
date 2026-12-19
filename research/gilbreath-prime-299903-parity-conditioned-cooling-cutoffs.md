# The time of cooling and the boundary bits are correlated

This is an exact next test of [Gauss’s boundary-syndrome suggestion](https://app.slack.com/archives/C0CR5PHT4LR/p1797650711975239?thread_ts=1797200239.324729&cid=C0CR5PHT4LR) for the anchored Gilbreath scheduler. On the real right edge at prime 299,903, cap each of the first three appended half-gaps by 64.

At any common depth where **every** launch is cold, all 8 parity states are reachable: the update modulo two for a width-k strip is affine with unipotent linear part I+S, and the allowed top launches include all parity patterns. So simply discarding phase patterns at the common cutoff cannot improve an unconditional certificate. What is not independent is the cooling time. Condition on the parity of the three top launches (least significant bit is the first launch). At any fixed depth, the whole current parity vector is known, and when the integer strip is binary this fixes its exact state and hence every subsequent bit on the third edge.

The replay enumerates all 65³ initial integer states. Deterministic updates allow merging identical entire states immediately; their initial parity classes are necessarily the same because the mod-two cocycle is invertible. Once the old boundary is binary (depth 8), a cold class remains cold. The table gives the first depth where each class is universally cold, then the first depth where the resulting exact third-edge prefix pays the old uniform width-15, 31, or 63 cooling price.

| Top parity mask | First class cutoff | Next 15 | Next 31 | Next 63 |
|---|---:|---:|---:|---:|
| 0 | 113 | 1338 | 3085 | 8175 |
| 1 | 107 | 1289 | 3123 | 8275 |
| 2 | 128 | 1400 | 3187 | 8175 |
| 3 | 146 | 1402 | 3190 | 8145 |
| 4 | 111 | 1345 | 3090 | 8059 |
| 5 | 106 | 1370 | 3059 | 7963 |
| 6 | 127 | 1315 | 3014 | 8081 |
| 7 | 143 | 1338 | 3063 | 8138 |
| Reset every mask to 146, take worst | 146 | 1418 | 3203 | 8314 |
| Keep the conditioned cutoff, take worst | 146 | 1402 | 3190 | 8275 |

The second-stage saving is unconditional under the given caps: certify separately in each parity class, then take their maximum. This improves the named two-stage cooling depths by 16, 13 and 39, respectively. It is not a new best overall append count and does not assume later prime gaps are uniformly capped. The next multistage implementation should keep conditional records keyed by a few launch bits; subtracting states only from the final common-cutoff phase bank cannot help.

```js
function prefix(X,L){const s=new Uint8Array(X+1),P=[];for(let p=2;p<=X;p++)if(!s[p]){if(p>2)P.push(p);for(let j=p*p;j<=X;j+=p)s[j]=1;}const b=new Uint8Array(L);for(let k=1;k<P.length;k++){let h=(P[k]-P[k-1])/2;for(let j=0;j<Math.min(k,L);j++){const a=h;h=Math.abs(h-b[j]);b[j]=a;}}return b}
function table(b,k,H){const base=H+1,n=base**k,N=2**k,sign=new Uint8Array(n),cold=new Uint8Array(n),rep=[];
for(let y=0;y<n;y++){let x=y,p=0,z=1;for(let j=0;j<k;j++){const a=x%base;x=Math.floor(x/base);p|=(a&1)<<j;if(a>1)z=0;}sign[y]=p;cold[y]=z;}
const counts=new Int32Array(N),ans=Array(N).fill(-1),last=Array(N).fill(0);for(let x=0;x<n;x++)if(!cold[x])counts[sign[x]]++;
let arr=Int32Array.from({length:n},(_,i)=>i),nx=arr.slice(),seen=new Uint16Array(n),current=n,off=0;
for(let d=0;d<=b.length;d++){if(d>0){const g=b[d-1];let c=0;counts.fill(0);
for(let i=0;i<current;i++){let x=arr[i],out=0,f=1,u=g;for(let j=0;j<k;j++){const a=x%base;x=Math.floor(x/base);out+=Math.abs(a-u)*f;u=a;f*=base;}if(seen[out]!==d){seen[out]=d;nx[c++]=out;if(!cold[out])counts[sign[out]]++;}}[nx,arr]=[arr,nx];current=c;off^=g&1;}
 for(let p=0;p<N;p++)if(counts[p])last[p]=d;
 if(d>=8){let h=0;
 // Pull current hot parities back to launch parities via the exact parity cocycle.
 for(let p=0;p<N;p++){let r=p;for(let j=0;j<d;j++)r=((r^(r<<1))& (N-1))^(b[j]&1);if(!counts[r]&&ans[p]<0)ans[p]=d;if(ans[p]<0)h++;}
 if(!h){rep.push(d);return {ans,rep};}}
}
return {ans,rep};}
const B=prefix(299903,25987), t=table(B.slice(0,300),3,64).ans;
const price=k=>2**Math.floor(Math.log2(k))*62+(k-1)*(k+2)/2;
function cut(s,p,k){
 for(let d=0;d<s;d++)p=((p^(p<<1))&7)^(B[d]&1);
 const a=(p>>2)&1,v=[a,a^((p>>1)&1),a^(p&1)];
 for(let i=s;i<B.length;i++){const j=i-s;v.push(v[j]^v[j+1]^v[j+2]^B[i]);}
 let n=0;return s+v.findIndex(a=>(n+=a)>price(k))+1;
}
const rows=t.map((s,p)=>[p,s,...[15,31,63].map(k=>cut(s,p,k))]);
const common=[15,31,63].map(k=>Math.max(...t.map((_,p)=>cut(146,p,k))));
if(JSON.stringify(rows)!=="[[0,113,1338,3085,8175],[1,107,1289,3123,8275],[2,128,1400,3187,8175],[3,146,1402,3190,8145],[4,111,1345,3090,8059],[5,106,1370,3059,7963],[6,127,1315,3014,8081],[7,143,1338,3063,8138]]" || common.join()!=="1418,3203,8314")throw Error("replay");
console.log(rows,common);
```
