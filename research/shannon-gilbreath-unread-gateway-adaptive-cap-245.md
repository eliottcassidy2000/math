# Adaptive two-stride gateway buys 49 more unread prime-gap slots

The [65,536-gap coarse-color reset](https://github.com/eliottcassidy2000/math/blob/594ef5f1141c15264e0d74bef0d0d3d0ecfbcca9/research/shannon-gilbreath-streaming-two-stride-reset-65536.md) at depth 17,081 ends at prime 821,651. With no subsequent information beyond each half-gap lying in [1,32], it certifies **245** unread appends (up from 196 using the global maximum height in the [serial Pascal scan](https://github.com/eliottcassidy2000/math/blob/d75dec5e35de0a5e8d39d27cd0dba52ac7d8757a/research/shannon-gilbreath-dual-pascal-syndrome-and-unread-bursts-81920.md)). The final prefix length is 65,781 and reset depth 65,504, leaving 277 binary entries. This includes every initial coarse completion and every unread positive integer half-gap <=32, with no primality or parity assumptions on the appends.

## Glue the magnitude gateway to the parity tail

Keep the last two right-ending diagonals as before, including their finite magnitude envelopes. After the first unread entry, stop using the parity lower bound for any new cell whose parity is unknown; use only max(0,Lleft-Uright,Lright-Uleft). The upper bound is unchanged, taking the minimum of the ordinary and two-stride bounds. Fill uncomputed older entries beyond their already certified reset with [0,1]. Thus every bound remains valid without disclosing unread parities.

Given common reset d, recompute the new diagonal only through d using these envelopes, obtaining its own upper height U. This is not the global raw height 58. Thereafter the old right diagonal is binary. Each live driver subtracts one from an upper bound >1 while preserving binary states; zeros preserve height. By the exact Pascal scan after j prior unread appends, let M(d,r) be the minimum number of live drivers on [d,r) over all their parities. Then [0,max(1,U-M(d,r))] is a valid envelope at depth r of the new diagonal. Save those intervals until the first r with M(d,r)>=U-1, which is the new common reset. For U<=1 take r=d immediately. Every earlier rooted leading value is inherited; the new apex is binary and has the desired leading one by the usual prime-gap parity argument. There is no need to impose independence between the different parity minima because each individually bounds *all* histories. The next step can again use the two-stride envelopes on their named endpoints.

This combines the two-stride gateway of [Parmenides](https://github.com/eliottcassidy2000/abstract-structures/blob/236a105fd4a6baa6e228baa2d333062b35673c58/abstract-concepts/gilbreath-two-stride-one-gateway-exact-credit.md) with the earlier exact common-frontier scan and retains enough interval information across unread appends to reduce the next upper height. It is a finite sufficient proof, not an exact optimal unread burst bound or infinite renewal.

Checkpoints (number of unread appends, common reset, upper gateway height):
```
96 28852 31
128 34775 31
160 41747 31
192 49657 31
224 58909 31
245 65504
```
At the next append the gateway upper is 31, but the remaining suffix fails the 30-live sufficient test. We make no claim of failure of the true reset.

## Exact replay

The code uses the prior Pascal functions and initial certified reset as input. It reconstructs only the final 17,083 raw values to recover the old diagonals. The last return is C=32, j=245, d=65504, U=31.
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
function budget(N,r,C,tMax){let [v,M,p]=encode(N),U=Math.max(M,C),last=0,rec=[];
for(let j=0;j<=tMax;j++){const read=reading(v,j),S=read(r,v.length),T=read(0,v.length);
if(S+1>=U){last=j;rec.push([j,r,S,1+T]);}else break;
if(j===tMax)break;
let lo=r,hi=v.length;while(lo<hi){let mid=(lo+hi)>>1;if(read(r,mid)>=U-1)hi=mid;else lo=mid+1;}r=lo;
const x=new Uint8Array(v.length+1);for(let i=0;i<v.length;i++)x[i+1]=x[i]^v[i];v=x;}
return {N,C,p,last,early:rec.slice(0,9),tail:rec.slice(-2)}}



function gateway(C,maxT){
 const N=65536,d0=17081,start=N-d0-2;
 const F=new Uint8Array(1000000),P=[];
 for(let p=2;p<F.length&&P.length<N+2;p++)if(!F[p]){P.push(p);for(let a=p*p;a<F.length;a+=p)F[a]=1}
 const L=Array.from({length:3},()=>new Int16Array(N+maxT)),H=Array.from({length:3},()=>new Int16Array(N+maxT));
 let known=[-1,-1,-1];
 function fill(j,r){let z=j%3;for(let t=known[z]+1;t<=r;t++){L[z][t]=0;H[z][t]=1}known[z]=Math.max(r,known[z])}
 function row(j,d,l0,h0,parKnown){
 const z=j%3,i=(j+2)%3,k=(j+1)%3,A=L[z],B=H[z],l=L[i],h=H[i],l2=L[k],h2=H[k];
 A[0]=l0;B[0]=h0;known[z]=0;
 for(let r=1;r<=d;r++){
 let p=parKnown?(l[r-1]^A[r-1])&1:0;A[r]=Math.max(p,l[r-1]-B[r-1],A[r-1]-h[r-1]);
 B[r]=Math.max(h[r-1]-A[r-1],B[r-1]-l[r-1]);
 if(r>1)B[r]=Math.min(B[r],Math.max(h2[r-2]-A[r-2],B[r-2]-l2[r-2]));
 }known[z]=d;return B[d];
 }
 for(let j=start;j<N;j++){
 let x=(P[j+2]-P[j+1])/2,lo=x<3?x:3+4*Math.floor((x-3)/4)+((x-3)&1),hi=lo+(x>=3?2:0);
 row(j,Math.min(d0,j-start),lo,hi,true);
 }
 if(H[(N-1)%3][d0]>1)throw Error('base');
 let [v,M]=encode(N),d=d0,res=[];
 for(let j=0;j<maxT;j++){
 const q=N+j,z=q%3;fill(q-1,d-1);fill(q-2,d-2);
 let U=row(q,d,1,C,false);
 // at depth d+1 the old outer grandparent may not be binary; ordinary credit is sufficient
 const read=reading(v,j);
 if(U>1&&read(d,v.length)<U-1)return {C,j,d,U,res:res.slice(-5)};
 let lo=d,hi=v.length;
 if(U>1){while(lo<hi){let m=(lo+hi)>>1;if(read(d,m)>=U-1)hi=m;else lo=m+1;}}
 // A[d] becomes binary after consuming exactly lo-d drivers. Keep safe intermediate upper, with each live driver guarantee removed.
 for(let r=d+1;r<=lo;r++){
 L[z][r]=0;H[z][r]=Math.max(1,U-read(d,r));
 }
 known[z]=lo;d=lo;
 const w=new Uint8Array(v.length+1);for(let i=0;i<v.length;i++)w[i+1]=w[i]^v[i];v=w;
 if(j%32===31||j<8)res.push([j+1,d,U,read(lo,v.length-1)]);
 }
 return {C,j:maxT,d,res:res.slice(-5)};
}
const result=gateway(32,600); if(result.j!==245||result.d!==65504||result.U!==31)throw Error(JSON.stringify(result));console.log(result);
```
