"use strict";
function lap(c,h){
 if(h===0){let b=0;for(let x of c)b+=x;return b}
 let Q=1;while(Q<h)Q*=2;const v=Uint8Array.from(c),K=Q-h;
 for(let a=K;a;a&=a-1){const d=a&(-a);for(let i=v.length-1;i>=d;i--)v[i]^=v[i-d];}
 for(let i=Q;i<v.length;i++)v[i]^=v[i-Q];
 const cost0=new Uint32Array(Q),cost1=new Uint32Array(Q);cost1.fill(1,0,h);
 for(let i=0;i<v.length;i++){const j=(h+i)&(Q-1);if(v[i])cost0[j]++;else cost1[j]++;}
 for(let l=Q;l>1;l/=2){
  const z=l/2;
  if(h<=z){for(let i=0;i<z;i++){cost0[i]+=cost0[i+z];cost1[i]+=cost1[i+z];}}
  else {h-=z;for(let i=0;i<z;i++){const a=cost0[i],b=cost1[i],c=cost0[i+z],d=cost1[i+z];cost0[i]=Math.min(a+c,b+d);cost1[i]=Math.min(a+d,b+c);}}
 }
 return h?Math.min(cost0[0],cost1[0]):cost0[0];
}
function checkSmall(){
 let c=0;
 for(let h=0;h<=5;h++)for(let L=1;L<=7;L++){
 let bank=new Uint16Array(2**L).fill(200);
 for(let x=0;x<2**(h+L);x++){
   let w=0,y=x,pc=0;for(let d=0;d<h;d++)y^=y>>>1;
   for(let v=x;v;v&=v-1)pc++;w=y&((1<<L)-1);
   bank[w]=Math.min(bank[w],pc);
 }
 for(let x=0;x<bank.length;x++){
   const bits=Uint8Array.from({length:L},(_,i)=>(x>>>i)&1);
   if(lap(bits,h)!==bank[x])throw Error(JSON.stringify({h,L,x,want:bank[x],got:lap(bits,h)}));c++;
 }
 }return c;
}
function data(n=32768,N=65536,L=900000){
 const bad=new Uint8Array((L>>1)+1),p=[];
 for(let x=3;x*x<=L;x+=2)if(!bad[x>>1])for(let j=x*x;j<=L;j+=2*x)bad[j>>1]=1;
 for(let x=3;x<=L&&p.length<=N;x+=2)if(!bad[x>>1])p.push(x);
 let D=0;for(let i=1;i<=N;i++)D=Math.max(D,(p[i]-p[i-1])/2-1);
 const b=Uint8Array.from(p.slice(0,n+1).reverse(),x=>(x>>1)&1);
 for(let k=1;k<=n;k<<=1)for(let i=0;i<=n;i++)if(i&k)b[i]^=b[i^k];
 return {b,n,N,D,last:p[N]};
}
function sweep(g){
 const {n,b,D}=g, a=new Uint32Array(n),c=new Uint32Array(n),vals=new Uint32Array(n+1);
 let v=Uint8Array.from(b.subarray(n/2+1)),L=v.length, Q=1,total=0,start=0,firstFail=-1,last=-1,lo=1e9,mh=-1;
 for(let i=0;i<L;i++)start+=v[i];
 vals[0]=start;if(start>=D){total++;last=0}else firstFail=0;
 for(let h=1;h<=n;h++){
   const x=v[0];
   for(let i=1;i<L;i++)v[i]^=v[i-1];
   if(h%2===1){--L;for(let i=0;i<L;i++)v[i]=v[i+1]^(x*+(((i+1)&(h-1))===0));}
   while(Q<h)Q*=2;
   a.fill(0,0,Q);c.fill(1,0,h);c.fill(0,h,Q);
   for(let i=0;i<L;i++){const j=(h+i)&(Q-1);if(v[i])a[j]++;else c[j]++;}
   let k=h;
   for(let l=Q;l>1;l>>=1){
    const z=l>>1;
    if(k<=z){for(let i=0;i<z;i++){a[i]+=a[i+z];c[i]+=c[i+z];}}
    else{k-=z;for(let i=0;i<z;i++){const x=a[i],y=c[i],v=a[i+z],w=c[i+z];a[i]=Math.min(x+v,y+w);c[i]=Math.min(x+w,y+v);}}
   }
   let value=k?Math.min(a[0],c[0]):a[0];vals[h]=value;
   if(h<=16384&&value<lo){lo=value;mh=h;}
   if(value>=D){total++;last=h;}else if(firstFail<0)firstFail=h;
 }
 for(let h=0;h<=n;h+=97){
    const w=lap(b.subarray(Math.ceil((n+h)/2)+1),h);
    if(vals[h]!==w)throw Error([h,w,vals[h]]);
 }
 return {count:total,firstFail,last,lo,mh,maxgap:D,prime:g.last,bins:Array.from({length:9},(_,i)=>[i*4096,vals[i*4096]]),tail:Array.from(vals.slice(Math.max(0,firstFail-8),firstFail+12))};
}
function capCheck(){
const L=900000,N=65536,s=new Uint8Array((L>>1)+1),p=[];
for(let x=3;x*x<=L;x+=2)if(!s[x>>1])for(let j=x*x;j<=L;j+=2*x)s[j>>1]=1;
for(let x=3;x<=L&&p.length<=N;x+=2)if(!s[x>>1])p.push(x);
let r=Uint8Array.from({length:N},(_,i)=>(p[i+1]-p[i])/2-1), counts=[];
for(let d=0;d<=512;d++){
 let m=0,n=0;for(let i=0;i<r.length;i++){m=Math.max(r[i],m);if(r[i]>1)n++;}
 if(d%16===0||m<=1)counts.push([d,m,n]);
 if(m<=1)return {counts,d,last:p[N]};
 for(let j=0;j+1<r.length;j++)r[j]=Math.abs(r[j]-r[j+1]);
 r=r.subarray(0,r.length-1);
}
return {counts,last:p[N]};
}
if(checkSmall()!==1524)throw Error("affine brute replay");
const first=sweep(data());
if([first.count,first.firstFail,first.last,first.lo,first.mh,first.maxgap,first.prime].join()!=="32488,32428,32519,3435,13040,56,821651")throw Error(JSON.stringify(first));
const second=data(49152);let left=1e9,at=-1;
for(let n=65196;n<=65536;n++){
  const h=n-second.n,A=Math.ceil(n/2)+1;
  const x=lap(second.b.subarray(A),h);
  if(x<left){left=x;at=n;}
}
if([left,at].join()!=="7948,65208")throw Error([left,at]);
const mag=capCheck();if(mag.d!==94||mag.last!==821651)throw Error(JSON.stringify(mag));
console.log({first,second:{left,at,num:341},cap:mag});
