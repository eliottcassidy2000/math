# Keep three appends on one Gilbreath parity history

[The two-append cycle budget](https://github.com/eliottcassidy2000/math/blob/233179776de0594cc60731647b18b61e8676ee5c/research/hadamard-gilbreath-two-append-shared-parity-cycle.md) ties the adjacent phases P−1 and P together at a dyadic period P. Take one more exact backward difference. The three perturbations at P−2,P−1,P are respectively

    x_i XOR x_(i+2),    x_i XOR x_(i+1),    x_i ,

where x is one periodic P-bit vector. The first identity uses the exact cancellation of the two middle XORs; no independent choice of shifts or endpoint signs is made. Given x, the deadline calculation is three nested first-hit positions, each needing the existing B guaranteed live bits. Maximize the final deadline over x. This solves the three-stage version of the sufficient live-hit strategy, not the exact integer cooling problem. The earlier stages retain their conservative independent resets.

Verified on the [same coarse 32,768-gap input and reset](https://github.com/eliottcassidy2000/math/blob/d96e9b8172e03394a7024a4ba966b7ddf33d1519/research/weil-gilbreath-coarse-band-whole-row-reset-32768.md):
```
P   cap   coupled-last-two   coupled-last-three   first maximizing phase mask
8    32        16061               16045                        1
8    64        16165               16162                       85
8   128        17350               17322                       71
16  256        24319               24267                    12294
16  128        19754               19704                     5284
16   64        17519               17463                    63479
```
The extra stage saves up to 56 binary-tail sites in this table with no new reads. The masks are numeric with residue i in bit i. Cases at P=16 with a 56-site gain have a unique maximizing mask. All masks were searched exactly here. The edge/vertex picture extends to a cycle with both nearest and next-nearest interactions. For larger P a natural exact implementation fixes candidate stage boundaries and carries the last two bits plus two running counts around the cycle; the two boundary bits are chosen once and checked at the wrap seam. That is a search over stage deadlines and bounded-width counts, not over all parity strings. This replay does not require or implement that larger-period optimization.

```js

function encode(N){const P=[],F=new Uint8Array(Math.ceil(2*N*Math.log(2*N)));for(let p=2;p<F.length&&P.length<N+2;p++)if(!F[p]){P.push(p);for(let z=p*p;z<F.length;z+=p)F[z]=1}
let A=new Uint8Array(N),M=0;for(let i=0;i<N;i++){const g=(P[i+2]-P[i+1])/2;A[N-1-i]=g&1;M=Math.max(M,g<3?g:3+4*Math.floor((g-3)/4)+((g-3)&1)+2)}
for(let h=1;h<N;h*=2)for(let i=0;i<N;i++)if(i&h)A[i]^=A[i^h];return [A,M,P.at(-1)]}
function price(c0,c1,j){for(let n=c0.length;n>1;n>>=1){const h=n>>1;
if(j<=h){for(let k=0;k<h;k++){c0[k]+=c0[k+h];c1[k]+=c1[k+h]}}
else {j-=h;for(let k=0;k<h;k++){const a=c0[k],b=c1[k],c=c0[k+h],d=c1[k+h];c0[k]=Math.min(a+c,b+d);c1[k]=Math.min(a+d,b+c)}}}
return j?Math.min(c0[0],c1[0]):c0[0]}
function reading(v,j){let P=1;while(P<j)P*=2;const PS=new Uint32Array(v.length+P);
for(let i=0;i<v.length;i++)PS[i+P]=PS[i]+v[i];
return (L,H)=>{const a=new Uint32Array(P),b=new Uint32Array(P);for(let i=0;i<P&&L+i<H;i++){const start=L+i,c=Math.ceil((H-start)/P),ones=PS[start+c*P]-PS[start];a[start%P]=ones;b[start%P]=c-ones;}
return price(a,b,j)}}

function costs(path,L,H,P){const z=new Int32Array(P),o=z.slice();for(let i=L;i<H;i++)(path[i]?o:z)[i%P]++;return [o,z];}
function minB(A,B,need,force,want,P){
 let best=1e9,n=need+1;
 for(let first=0;first<2;first++){
 let dp=new Int32Array(2*n).fill(1e9);dp[first*n]=0;
 for(let i=0;i<P;i++){
  const nd=dp.slice().fill(1e9);
  for(let x=0;x<2;x++)for(let y=0;y<2;y++){if(i===P-1&&y!==first||i===force&&(x^y)!==want)continue;const ac=A[x^y][i],bc=B[x][i];for(let m=0;m+ac<=need;m++){const j=y*n+m+ac;nd[j]=Math.min(nd[j],dp[x*n+m]+bc);}}
  dp=nd;
 }
 best=Math.min(best,dp[first*n+need]);}
 return best;
}
function integrate(v){const z=new Uint8Array(v.length+1);for(let i=0;i<v.length;i++)z[i+1]=z[i]^v[i];return z;}
function first(read,r,R,B){if(read(r,R)<B)return Infinity;let lo=r,hi=R;while(lo<hi){let z=(lo+hi)>>1;if(read(r,z)>=B)hi=z;else lo=z+1;}return lo;}
function solve(C,P){let [v,M]=encode(32768),r=14899,B=Math.max(C,M)-1;
 for(let j=0;j<P-1;j++){r=first(reading(v,j),r,v.length,B);if(!Number.isFinite(r))return null;v=integrate(v);}
 const w=integrate(v), sMax=first(reading(v,P-1),r,v.length,B), tInd=first(reading(w,P),sMax,w.length,B);
 let low=sMax,high=Math.min(tInd,w.length);function bad(t){for(let s=r+B;s<=sMax;s++){if(s>t)return true;const A=costs(v,r,s-1,P),D=costs(w,s,t,P),want=v[s-1]^1;if(minB(A,D,B-1,(s-1)%P,want,P)<B)return true;}return false;}
 if(bad(high))return {C,P,M,r,sMax,tInd,no:true};
 while(low<high){let z=(low+high)>>1;if(bad(z))low=z+1;else high=z;}return {C,P,M,r,sMax,tInd,tJoint:low,saving:tInd-low};
}

function all3(C,P){
 let [v,M]=encode(32768),r=14899,B=Math.max(C,M)-1;
 for(let j=0;j<P-2;j++){r=first(reading(v,j),r,v.length,B);if(!Number.isFinite(r))return null;v=integrate(v);}
 const a=[v,integrate(v)];a.push(integrate(a[1]));
 const tables=a.map(v=>{const T=new Uint32Array(v.length+P);for(let i=0;i<v.length;i++)T[i+P]=T[i]+v[i];return T});
 function get(arm,L,H,mask){let s=0,T=tables[arm];for(let i=L;i<Math.min(H,L+P);i++){
   const n=Math.ceil((H-i)/P),z=T[i+n*P]-T[i];s+=(mask>>(i&(P-1)))&1?n-z:z;
 }return s;}
 function deadline(arm,L,mask){let H=a[arm].length;if(L+B>H||get(arm,L,H,mask)<B)return Infinity;
   let l=L+B-1,h=H;while(l+1<h){let m=(l+h)>>1;if(get(arm,L,m,mask)>=B)h=m;else l=m;}return h;}
 const mod=(1<<P)-1,rot=(x,k)=>(x>>>k)|((x<<(P-k))&mod);
 let best=-1,win=0,count=0;
 for(let x=0;x<=mod;x++){
  const u=deadline(0,r,x^rot(x,2)),s=deadline(1,u,x^rot(x,1)),z=deadline(2,s,x);
  if(z>best){best=z;win=x;count=1;}else if(z===best)count++;
 }
 return {C,P,r,B,best,win,count,two:solve(C,P).tJoint};
}
for(const [C,P,best,win,count,two] of [[32,8,16045,1,1,16061],[64,8,16162,85,2,16165],[128,8,17322,71,3,17350],[256,16,24267,12294,1,24319],[128,16,19704,5284,1,19754],[64,16,17463,63479,1,17519]]){
 const r=all3(C,P);if([r.best,r.win,r.count,r.two].join()!==[best,win,count,two].join())throw Error(C);
}
```

The stronger deterministic staircase certificate still depends on a previous binary reset and on the stated cap. No infinite renewal claim follows.
