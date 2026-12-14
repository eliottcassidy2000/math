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
function data(n){
 const N=n,L=2000000,bad=new Uint8Array((L>>1)+1),p=[];
 for(let x=3;x*x<=L;x+=2)if(!bad[x>>1])for(let j=x*x;j<=L;j+=2*x)bad[j>>1]=1;
 for(let x=3;x<=L&&p.length<=N;x+=2)if(!bad[x>>1])p.push(x);
 let D=0;for(let i=1;i<=N;i++)D=Math.max(D,(p[i]-p[i-1])/2-1);
 const b=Uint8Array.from(p.slice(0,n+1).reverse(),x=>(x>>1)&1);
 for(let k=1;k<=n;k<<=1)for(let i=0;i<=n;i++)if(i&k)b[i]^=b[i^k];
 return {b,n,N,D,last:p[N]};
}
function forward(n,D){
 const {b,last}=data(n);
 let R=110,j=0,minPay=Infinity,probes=0;const milestones=[];
 for(;;j++){
  const limit=n+j;
  const test=(end)=>{++probes;return end<=R+j?0:lap(b.subarray(R+1,end-j+1),j);};
  let lo=R+j,hi=lo+1;
  for(;hi<limit&&test(hi)<D-1;){lo=hi;hi=Math.min(limit,R+j+2*(hi-R-j));}
  if(hi>limit||test(hi)<D-1)break;
  while(hi-lo>1){const m=(hi+lo)>>1;if(test(m)>=D-1)hi=m;else lo=m;}
  const min=lap(b.subarray(hi+1),j+1);
  if(min<D-1)break;
  R=hi;
  minPay=Math.min(minPay,min);
  if((j+1)%50===0)milestones.push([j+1,R,min]);
 }
 return {n,probes,advance:j,R,lastOld:last,minPay,milestones};
}
if(checkSmall()!==1524)throw Error("small affine replay");
const g=data(131072);
if(g.last!==1742563||g.D!==65)throw Error("wrong anchor");
const cases=[65,80,100,128,256,512].map(D=>forward(131072,D));
if(cases.map(x=>x.advance).join()!=="374,348,318,284,181,105")throw Error(JSON.stringify(cases));
if([cases[0].R,cases[0].minPay].join()!=="130705,128")throw Error("front");
const W=Math.ceil((g.n+1)/2),oneCap=1+lap(g.b.subarray(111,W+1),0),onePay=lap(g.b.subarray(W+1),1);
if([oneCap,onePay].join()!=="32717,32705")throw Error("one step");
console.log({cases,oneCap,onePay});
