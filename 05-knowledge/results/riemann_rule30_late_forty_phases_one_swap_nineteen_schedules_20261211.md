# All 40 late Rule 30 phases: one fixed swap, 19 schedules, no field gains

[Rotation-only schedules](https://github.com/eliottcassidy2000/math/commit/0fdd7fa347cb6fbd7bb1c5ac6004a0d362ca9db9) can make at most 24 late phases pairwise uniform at cyclic width eight. [Phase-dependent field gains](https://github.com/eliottcassidy2000/math/commit/02d4bde8ab6c4fea6c01f368f9be4d26e3b62f6a) can get all 40, and [two odd-phase swaps](https://app.slack.com/archives/C0CR5PHT4LR/p1796975866740849) give another permutation-only solution. A single shared swap suffices, with all 40 phases pairwise uniform on 19 full-weight schedules. The weight of each row is fixed for the entire history. The only non-rotational wiring appears in one schedule.

## Construct the bank

Label times 16–55 by the binary expansion of time minus 16. For each of the six label bits and each \(r\in\{1,3,4\}\), install 255 independent rows, one per nonzero Nim weight. In this schedule rotate the output left by r at times having label bit 1, and otherwise read it unchanged. For every pair h<k, the most significant differing bit is 0 at h and 1 at k. So all three relative phases are available without reversing the direction of a rotation or requiring two complement schedules.

Install another 255 independent rows. At even times, swap bits 0 and 1, then rotate left by three; at odd times read unchanged. Across the 19 schedules there are 4,845 independent starting rows, reused throughout all 40 times. There is no all-unchanged schedule, no phase-dependent field scalar, and no input refresh. Rotations \(\{4,5,7\}\) also work in place of \(\{1,3,4\}\).

## Exact cover reduction

For time pair h<k, mask pair (a,b) and row weight w, the signed factor is the inner product on the 256 seeds of the two signs with masks \(P_h^\mathsf{T}L_w a\) and \(P_k^\mathsf{T}L_w b\). The mark \(P_t\) acts before weighting; \(L_w\) is the transpose Nim multiplier. Walsh coefficients multiply across independent rows. Full weight schedules let us normalize b to 1 whenever it is nonzero. The axes are covered by the rotation schedules: every phase has some balanced output character, and for one time alone any invertible spatial permutation maps the full nonzero mask set onto itself.

The replay scans ten paired types on 780 time pairs and 256 normalized masks: eight relative rotations, plus the two single schedules applying the same swap-then-left-three operation at even or odd times. In the transpose mask action, the swap comes **after** right rotation by three. The eight rotations leave 100 normalized cases. The single even-time schedule kills all 100, and eight of those cases survive the odd-time schedule too. Selecting a subset of the ten types with costs one for rotation 0, six for each other rotation, and one per parity schedule gives optimum 19: precisely the two sets of three phases above, both with the even-time swap schedule. This is optimal only within this ten-type cover model and these schedule costs; it is not a lower bound for arbitrary schedules or partial banks, and the result is not 40-way joint independence.

## Exact replay (JavaScript)

```js
const n=8,N=256,M=255,p=new Uint8Array(N);
for(let i=1;i<N;i++)p[i]=p[i>>1]^(i&1);
function mul(a,b,n=8){
 if(n===1)return a&b;
 let h=n>>1,m=(1<<h)-1,A=a&m,B=a>>h,C=b&m,D=b>>h,z=mul(B,D,h);
 return (mul(A,C,h)^mul(1<<(h-1),z,h))|((mul(A,D,h)^mul(B,C,h)^z)<<h);
}
const T=Array.from({length:N},(_,w)=>Array.from({length:N},(_,a)=>{
 let mask=0;for(let i=0;i<n;i++)mask|=p[mul(w,1<<i)&a]<<i;return mask;
}));
const rr=(x,r)=>((x>>r)|(x<<(n-r)))&M;
const step=x=>rr(x,7)^(x|rr(x,1));

function pop(x){x-=x>>>1&0x55555555;x=(x&0x33333333)+(x>>>2&0x33333333);return ((x+(x>>>4)&0x0f0f0f0f)*0x01010101)>>>24;}
const A=[];let f=Array.from({length:N},(_,x)=>x);
for(let h=0;h<=55;h++){
 let ar=new Uint32Array(N*8);
 for(let a=0;a<N;a++)for(let x=0;x<N;x++)ar[a*8+(x>>5)]|=p[a&f[x]]<<(x&31);
 A.push(ar);f=f.map(step);
}


const swap=(x,i,j)=>((x>>i^x>>j)&1)?x^(1<<i)^(1<<j):x;
function ok(h,k,a,w,r,i,j){
 const x=T[w][a]*8, y=swap(rr(T[w][1],r),i,j)*8;
 let z=0;for(let t=0;t<8;t++)z+=pop(A[h][x+t]^A[k][y+t]);return z===128;
}

function phaseok(h,k,a,w,type){
 let x=T[w][a], y=T[w][1];if(type===8||type===9){
  if((h&1)===(type&1))x=swap(rr(x,3),0,1);
  if((k&1)===(type&1))y=swap(rr(y,3),0,1);
 }else y=rr(y,type);
 let z=0;for(let i=0;i<8;i++)z+=pop(A[h][x*8+i]^A[k][y*8+i]);return z===128;
}
const fs=new Uint32Array(1024), witnesses={};
for(let h=16;h<56;h++)for(let k=h+1;k<56;k++)for(let a=0;a<N;a++){
 let m=0;for(let r=0;r<10;r++)for(let w=1;w<N;w++)if(phaseok(h,k,a,w,r)){m|=1<<r;break;}
 fs[m]++;if(!witnesses[m])witnesses[m]=[h,k,a];
}
let best=100,list=[];
for(let s=0;s<1024;s++){
 let cost=+(s&1)+6*pop(s&254)+pop(s&768);
 if(cost>best)continue;
 if(fs.every((z,k)=>!z||(k&s))){
  if(cost<best)list=[];best=cost;list.push(s);}
}

const summary=fs[256]+fs[768];
for(let h=16;h<56;h++){
 let balanced=false;
 for(let b=1;b<N;b++){
  let z=0;for(let j=0;j<8;j++)z+=pop(A[h][b*8+j]);
  if(z===128){balanced=true;break;}
 }if(!balanced)throw Error("marginal");
}
if(fs[256]!==8||fs[768]!==92||summary!==100||best!==19||String(list)!=="282,432"
 ||fs.reduce((a,b)=>a+b,0)!==780*256)throw Error("cover census");

```
