# Pair-transport diamond: a tighter exact local envelope

This implements the [unordered fold transport bank](https://github.com/eliottcassidy2000/math/blob/eee7d90da00116d73f93d093596f87790fedf74b/research/shannon-gilbreath-unordered-overlap-tree-rigidity-and-transport.md) together with [Hardy's independent-box diamond](https://github.com/eliottcassidy2000/math/blob/502443be2487552cf8c974daf3f06fe973c79b4d/research/hardy-gilbreath-streaming-exact-diamond-reset-audit.md). Instead of only intervals for a,b,c at depth r-2, keep pair-distance caps D_ab,D_bc,D_ac. Compute the exact maximum of ||a-b|-|b-c|| over that constrained local box.

For each admissible center b and signs of a-b,c-b, write u=|a-b| and v=|c-b|. Their feasible parity intervals [u0,u1] and [v0,v1] come from intersecting the original coordinate intervals with the half-lines and with the caps D_ab,D_bc. If the signs agree, the remaining constraint is |u-v|<=D_ac; the attainable absolute differences have the fixed parity, so the largest is min(D_ac,max(u1-v0,v1-u0)) whenever the intervals admit that constraint. If the signs differ, u+v<=D_ac. Provided u0+v0<=D_ac, the largest difference is
    max(min(u1,D_ac-v0)-v0, min(v1,D_ac-u0)-u0).
All cuts are parity-rounded, and the distance caps have the corresponding parity, so the endpoint choices attain these formulas. Take the maximum over b and four sign choices. This is an exact local maximum (only the outer local system is a relaxation of the true full cone). It can tighten the independent-box diamond even though every local pair cap was individually attained or valid.

## A concrete consecutive-prime witness

At primes **37799,37811,37813,37831,37847,37853**, the half-gap word is (6,1,9,8,3). Allow the original four-wide band with parity, giving 16 possible tapes. In the depth-two row the three boxes are [1,5], [3,7], [2,6], with pair caps 4,5,5 respectively for ab,bc,ac. The ordinary/independent-box bound at depth four is [1,5]. The constrained diamond tightens it to [1,3], exactly. Enumerating the 16 possible raw completions gives thirteen apices 1 and three apices 3. No extra read of the actual raw gaps is required. This is a strict gain for a real prime cone, despite no change to the final binary-reset depth in the tested large prefixes.

## Reset calibration

The plain K-offset transport bank certifies 4,096 coarse gaps at depth 1,338 using K=2, versus 1,904 with K=1; K=3,4,8 give 1,338 too. At 16,384 gaps, depth 1,024, the number of unresolved nonbinary cells drops from 6,683 (K=1) to 6,220 (K=2) and 5,883 (K=4). At depth 2,048 K=4 gives 1,936 instead of 2,275. The terminal reset still occurs at 4,805 for all tested banks. For the combined constrained diamond, the terminal depths at 4,096 and 8,192 are 1,275 and 2,022, respectively, the same as Hardy's independent diamond; the stricter local update count rises from 714 to 731 and from 1,723 to 1,759 in these row-based replays. They use the same raw palette and no assumed prior reset.

The relevant lesson is to carry this extra information to the terminal gateway, not to count every local improvement as a new wall certificate.

## Exact transport closure

At K=2 the stored pair caps can be closed under all triangle inequalities in linear time: a forward pass updates adjacent edge i,i+1 by its path through i-1, a reverse pass by its path through i+2, then the distance-two edges are tightened by the sum of the adjacent edges. This is exact shortest-path closure for all edges in the bandwidth-two graph. Any shortest simple path joining adjacent vertices without their direct edge lies on one side of the separator {i,i+1}; the two passes compute the two side costs. For i,i+2 a path avoiding i+1 must use their direct edge, since it is the only edge crossing the cut after removing i+1. This closure costs O(N) per row and cannot worsen any bound. The exact closure preserves the observed terminal reset depths at 1,024, 4,096, 8,192 and 16,384 tested here.

## Replay

Combined constrained-diamond code (the last count records strict local refinements compared with the input to each local stage):
```js
function test(N,K){let P=[],F=new Uint8Array(Math.ceil(2*N*Math.log(2*N)));for(let p=2;p<F.length&&P.length<N+2;p++)if(!F[p]){P.push(p);for(let z=p*p;z<F.length;z+=p)F[z]=1}
let L=new Int16Array(N),H=new Int16Array(N),A=L.slice(),B=H.slice(),L2=L.slice(),H2=H.slice(),D=Array.from({length:K+1},()=>new Int16Array(N)),E=D.map(x=>x.slice()),D2=D.map(x=>x.slice());
const dist=(a,b,q)=>a>0?a:b<0?-b:(-a)%q===0?0:Math.min((-a)%q,q-(-a)%q);
for(let i=0;i<N;i++){let x=(P[i+2]-P[i+1])/2;L[i]=x<3?x:3+4*Math.floor((x-3)/4)+((x-3)&1);H[i]=L[i]+(x>=3?2:0)}
for(let k=1;k<=K;k++)for(let i=0;i+k<N;i++)D[k][i]=Math.max(H[i]-L[i+k],H[i+k]-L[i]);
let wins=0;
for(let r=1;r<N;r++){let n=N-r,max=0;for(let i=0;i<n;i++){
 let p=(L[i]^L[i+1])&1,l=Math.max(p,L[i]-H[i+1],L[i+1]-H[i]),h=D[1][i];
 if(r>1&&h>l){const a=L2[i],b=H2[i],c=L2[i+2],e=H2[i+2],f=L2[i+1],g=H2[i+1];
 function ub(x){let an=x<a?a-x:x>b?x-b:(x-a)&1,cn=x<c?c-x:x>e?x-e:(x-c)&1;return Math.max(Math.max(x-a,b-x)-cn,Math.max(x-c,e-x)-an)}
 let u=f===g?ub(f):Math.max(ub(f),ub(g)),m=Math.min(dist(a-e,b-c,2),dist(a+c-2*g,b+e-2*f,a+c===b+e?4:2));
 if(u<h||m>l)wins++;h=Math.min(h,u);l=Math.max(l,m);
 if(K>=2&&h>l){
 const da=D2[1][i],dc=D2[1][i+1],dz=D2[2][i];let mx=-1;
 for(let x=f;x<=g&&mx<h;x+=2){
   for(let sa of [-1,1])for(let sc of [-1,1]){
      let al=Math.max(0,sa===1?a-x:x-b),ah=Math.min(da,sa===1?b-x:x-a),cl=Math.max(0,sc===1?c-x:x-e),ch=Math.min(dc,sc===1?e-x:x-c);
      al+=((al^(a-x))&1);ah-=((ah^(a-x))&1);cl+=((cl^(c-x))&1);ch-=((ch^(c-x))&1);
      if(al>ah||cl>ch)continue;
      if(sa===sc){if(Math.max(0,al-ch,cl-ah)>dz)continue;mx=Math.max(mx,Math.min(dz,Math.max(ah-cl,ch-al)));}
      else{if(al+cl>dz)continue;mx=Math.max(mx,Math.min(ah,dz-cl)-cl,Math.min(ch,dz-al)-al);}
   }
 }
 if(mx<0)throw Error(['empty pair box',r,i]);
 if(mx<h)wins++;h=Math.min(h,mx);
 }
 }
 A[i]=l;B[i]=h;if(h>max)max=h;if(l>h)throw Error([r,i,l,h])}
if(max<=1)return [N,K,r,n,P.at(-1),wins];
for(let k=1;k<=K;k++){let a=D[k],b=D[k-1],c=D[k+1],e=E[k];for(let i=0;i+k<n;i++){let v=Math.max(B[i]-A[i+k],B[i+k]-A[i]);if(v<=1){e[i]=v;continue}let cross=c?c[i]:Math.max(H[i]-L[i+k+1],H[i+k+1]-L[i]);e[i]=Math.min(v,a[i]+a[i+1],cross+b[i+1])}}
[L2,L,A]=[L,A,L2];[H2,H,B]=[H,B,H2];[D2,D,E]=[D,E,D2]}
return [N,K,"failed"]}
console.log([4096,8192].flatMap(N=>[2,3].map(K=>test(N,K))));
```

Plain comparison bank (K>=1):
```js
function test(N,K){let P=[],F=new Uint8Array(Math.ceil(2*N*Math.log(2*N)));for(let p=2;p<F.length&&P.length<N+2;p++)if(!F[p]){P.push(p);for(let z=p*p;z<F.length;z+=p)F[z]=1}
let L=new Int16Array(N),H=new Int16Array(N),A=L.slice(),B=H.slice(),D=Array.from({length:K+1},()=>new Int16Array(N)),E=D.map(x=>x.slice());
for(let i=0;i<N;i++){let x=(P[i+2]-P[i+1])/2;L[i]=x<3?x:3+4*Math.floor((x-3)/4)+((x-3)&1);H[i]=L[i]+(x>=3?2:0)}
for(let k=1;k<=K;k++)for(let i=0;i+k<N;i++)D[k][i]=Math.max(H[i]-L[i+k],H[i+k]-L[i]);
for(let r=1;r<N;r++){let n=N-r,max=0;for(let i=0;i<n;i++){A[i]=Math.max((L[i]^L[i+1])&1,L[i]-H[i+1],L[i+1]-H[i]);B[i]=D[1][i];if(B[i]>max)max=B[i];if(A[i]>B[i])throw Error([r,i])}
if(max<=1)return [N,K,r,n,P.at(-1)];
for(let k=1;k<=K;k++){let a=D[k],b=D[k-1],c=D[k+1],e=E[k];for(let i=0;i+k<n;i++){let v=Math.max(B[i]-A[i+k],B[i+k]-A[i]);if(v<=1){e[i]=v;continue}let cross=c?c[i]:Math.max(H[i]-L[i+k+1],H[i+k+1]-L[i]);e[i]=Math.min(v,a[i]+a[i+1],cross+b[i+1])}}[L,A]=[A,L];[H,B]=[B,H];[D,E]=[E,D]}
return [N,K,"failed"]}
console.log([1024,4096,8192,16384].flatMap(N=>[1,2,4].map(K=>test(N,K))));
```

A finite exact local test, not a proof of indefinite renewal.
