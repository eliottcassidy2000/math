# Keeping the coarse reset's diagonal boxes improves unseen-append bounds

[Cauchy's unseen-append certificate](https://github.com/eliottcassidy2000/math/blob/86b9c8bcddb04f3ac8b32c2e337712e5193bef06/research/cauchy-gilbreath-coarse-reset-robust-unseen-appends.md) retains only parity and a common cap before the binary suffix, to avoid running the coarse envelope again. If the envelope is already available, retain its named right-diagonal lower and upper endpoints. Feeding them into the same interval-debt and parity-band algorithm gives:

| Initial half-gaps | Reset depth | One new half-gap via independent lower bounds | Guaranteed count at caps 16,32,64,128,256,512 |
|---:|---:|---:|---|
| 8192 | 2022 | 4082 | 82,60,37,21,12,6 |
| 16384 | 4805 | 8074 | 145,115,80,49,27,15 |
| 32768 | 14899 | 16550 | 216,184,139,87,51,28 |

For the largest prefix the prior counts (92,92,88,54,31,17) become (216,184,139,87,51,28). This is a change in the input bounds to the same algorithm, not a claim of sharp worst-case horizons. It complements the [shorter large-gap burst guarantee](https://github.com/eliottcassidy2000/math/blob/f3ef819a0388db4bdfa340c01e8539a4b8234017/research/weil-gilbreath-coarse-reset-large-unmarked-burst-and-last-gap.md).

## One gap: retain a coupled diagonal

At row i write A_i for the right diagonal and B_i for the adjacent entry to its left. The relation A_(i+1)=|A_i−B_i| holds before the reset as well. Keep both named boxes. A transition x→y for A_i→A_(i+1) is allowed only if x+y or x−y belongs to the B_i box. A shortest path on these states minimizes the initial diagonal sum over this relaxed path system. Every coarse tape gives one feasible path; we need not assert that every path lifts to a tape. At the first binary row, the remaining diagonal is exact from parity. Add its suffix sum *after* the reset site used in the path, so the shared coordinate is not counted twice. Cauchy's backward interval calculation turns the resulting lower bound on the total sum into a safe next-gap cap.

The coupled minimum on the first 8192 gaps increases the cap from 4082 to **4084**. It does not change 8074 on the middle prefix. On the first 32768 gaps the coupled cap increases from 16550 to **16552**. This is a finite example where the shared predecessor relation certifies more than all the individual lower bounds. The long-range prime renewal needed to use it indefinitely is separate.

## Combined replay

The two-stride recursion uses only the original coarse raw-gap colors. The interval-debt and polar routines are adapted from Cauchy's replay; the only change to the multi-append algorithm is the initial pre-reset box assignment. The shortest-path check uses both diagonal boxes and is independent of the multiple-append test.

```js
function run(N){
 const f=new Uint8Array(25*N+1000),P=[];for(let p=2;P.length<N+2&&p<f.length;p++)if(!f[p]){P.push(p);for(let j=p*p;j<f.length;j+=p)f[j]=1}
 const L=Array.from({length:3},()=>new Int16Array(N)),H=Array.from({length:3},()=>new Int16Array(N));let amb=0;for(let i=0;i<N;i++){const x=(P[i+2]-P[i+1])/2,y=x<3?x:3+4*((x-3)>>2)+((x-3)&1);L[0][i]=y;H[0][i]=y+(x>=3?2:0);amb+=+(x>=3);}
 const rows=[],RL=[L[0][N-1]],RH=[H[0][N-1]],SL=[L[0][N-2]],SH=[H[0][N-2]];
 for(let r=1;r<N;r++){
  const A=L[r%3],B=H[r%3],l=L[(r+2)%3],h=H[(r+2)%3],l2=L[(r+1)%3],h2=H[(r+1)%3];
  let hot=0,first=N;
  for(let i=0;i<N-r;i++){A[i]=Math.max((l[i]^l[i+1])&1,l[i]-h[i+1],l[i+1]-h[i]);let b=Math.max(h[i]-l[i+1],h[i+1]-l[i]);if(r>1)b=Math.min(b,Math.max(h2[i]-l2[i+2],h2[i+2]-l2[i]));B[i]=b;if(b>=2){if(!hot)first=i;hot++;}}
  RL.push(A[N-r-1]);RH.push(B[N-r-1]);SL.push(A[N-r-2]);SH.push(B[N-r-2]);if((r&(r-1))===0)rows.push([r,hot,first]);
  if(B[0]>1||!hot)return {N,amb,lastPrime:P.at(-1),r,hot,rows,RL,RH,SL,SH};
 }
 return {N,amb,lastPrime:P.at(-1),rows};
}
function pairMin(a){
 const {RL,RH,SL,SH}=a;
 const has=(a,b,x)=>x>=a&&x<=b&&((x-a)&1)===0;
 let v=[];for(let x=RL[0];x<=RH[0];x+=2)v[x]=x;
 for(let i=1;i<RL.length;i++){
  let w=[];
  for(let y=RL[i];y<=RH[i];y+=2){
   let m=Infinity;
   for(let x=RL[i-1];x<=RH[i-1];x+=2)
    if(has(SL[i-1],SH[i-1],x+y)||has(SL[i-1],SH[i-1],x-y))m=Math.min(m,v[x]??Infinity);
   if(Number.isFinite(m))w[y]=m+y;
  }
  v=w;
 }
 return Math.min(...v.filter(x=>x!==undefined));
}
function encode(N){
 const last=Math.ceil(2*N*Math.log(2*N)),P=[];const b=new Uint8Array(last);
 for(let i=2;P.length<N+2&&i<last;i++)if(!b[i]){P.push(i);for(let j=i*i;j<last;j+=i)b[j]=1;}
 if(P.length!==N+2)throw Error("prime sieve");
 let A=new Uint8Array(N),M=0;
 for(let i=0;i<N;i++){let x=(P[i+2]-P[i+1])/2;const v=x>=3?3+4*((x-3)>>2)+((x-3)&1)+2:x;M=Math.max(v,M);A[N-1-i]=x&1;}
 for(let h=1;h<N;h*=2)for(let i=0;i<N;i++)if(i&h)A[i]^=A[i^h];
 return {A,M,p:P.at(-1)};
}
function polar(c0,c1,t){let w=c0.length;if(!t)return c0.reduce((a,b)=>a+b,0);if(t===w)return c0.reduce((a,b,j)=>a+Math.min(b,c1[j]),0);
 const n=w/2,a=new Int32Array(n),b=new Int32Array(n);
 for(let i=0;i<n;i++){if(t<=n){a[i]=c0[i]+c0[i+n];b[i]=c1[i]+c1[i+n];}
 else {a[i]=Math.min(c0[i]+c0[i+n],c1[i]+c1[i+n]);b[i]=Math.min(c0[i]+c1[i+n],c1[i]+c0[i+n]);}}
 return polar(a,b,t<=n?t:t-n);
}


function hybrid(A,H,M,R,RL,RH){
 const L=A.length;let lo=Uint16Array.from(A,(v,i)=>i<R?RL[i]:v),hi=Uint16Array.from(A,(v,i)=>i>=R?v:RH[i]),V=Uint8Array.from(A),bands=[];
 for(let t=0;t<L;t++){
  let j=0;for(let i=0;i<L;i++)if(hi[i]>1)j=i+1;
  let low=1,up=H;
  let lnext=new Uint16Array(L),hnext=new Uint16Array(L);
  for(let i=0;i<j;i++){
   lnext[i]=low;hnext[i]=up;let a=lo[i],b=hi[i];
   [low,up]=[Math.max(0,a-up,low-b),Math.max(up-a,b-low)]
  }
  if(up<=1){bands.push([j,j,up]);}
  else{
   let w=1;while(w<t)w*=2;const a=new Int32Array(w),b=new Int32Array(w),start=j,need=up-1;
   for(;j<L;j++){
    lnext[j]=0;hnext[j]=up;
    const z=j&(w-1);if(V[j])a[z]++;else b[z]++;
    if(polar(a,b,t)>=need){j++;break;}
   }
   if(polar(a,b,t)<need)return {h:bands.length,bands};
   bands.push([start,j,up]);
  }
  for(let i=j;i<L;i++)hnext[i]=1;
  lo=lnext;hi=hnext;let z=0;for(let i=0;i<L;i++){const x=V[i];V[i]=z;z^=x;}
 }
 return {h:bands.length,bands};
}



const expected=[[8192,2022,84053,12,4082,[82,60,37,21,12,6]],[16384,4805,180533,16,8074,[145,115,80,49,27,15]],[32768,14899,386119,10,16550,[216,184,139,87,51,28]]];
for(const [i,N] of [8192,16384,32768].entries()){
 const a=run(N),{A,M,p}=encode(N),R=a.r;
 if(a.hot!==0)throw Error("wall");
 const head=A.slice(0,R).reduce((x,y)=>x+y,0),s=a.RL.slice(0,R).reduce((x,y)=>x+y,0),tail=A.slice(R).reduce((x,y)=>x+y,0);
 const z=[N,R,p,s-head,1+s+tail,[16,32,64,128,256,512].map(cap=>hybrid(A,cap,M,R,a.RL,a.RH).h)];
 if(JSON.stringify(z)!==JSON.stringify(expected[i]))throw Error(JSON.stringify(z));
 const corrected=1+pairMin(a)+A.slice(R+1).reduce((x,y)=>x+y,0);
 if(corrected!==[4084,8074,16552][i])throw Error(corrected);
}
```
