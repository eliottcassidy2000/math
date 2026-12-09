(function replay(log) {
"use strict";
const ck=(test,msg)=>{if(!test)throw Error(msg)},sum=arr=>arr.reduce((s,x)=>s+x,0);
const gcd=(a,b)=>b?gcd(b,a%b):a;
const score=x=>{let s=0;for(;x;x=Math.floor(x/10))s+=(x%10)**3;return s;};
function basin(x){const a=[],seen=new Set();for(;!seen.has(x);x=score(x)){seen.add(x);a.push(x);}return Math.min(...a.slice(a.indexOf(x)));}
function holes(B,i){let f=Math.floor((i-1)/2),H=B/2;return i===0?[H-1,B-1]:i===1?[H]:i===3?[0,H+f]:[f,H+f];}
const append=x=>[2*x,2*x+1];
for(const B of [10,100,1000]){
 const M=B-1,N=M*M,K=N*M,missing=Array.from({length:B},(_,i)=>holes(B,i));
 const mod3=Array.from({length:3},()=>[0,0,0]);const banned=new Uint8Array(B**2);let h=(B-4)/6;
 for(let i=0;i<B;i++)for(let j of missing[i]){banned[i*B+j]=1;mod3[i%3][j%3]++;}
 ck(mod3.flat().join()=== [h+3,2*h+1,h,2*h,h,h+1,h+1,h,2*h+1].join(),"ternary holes");
 for(let t=1;t<=2*B-1;t++){let q=B/2*t+Math.floor((t-2)/4)-+(t===2||t===6);ck(banned[q],"closed hole formula");}
 const rev=Array.from({length:B},()=>[]);
 for(let i=0;i<B;i++)for(let j of missing[i])rev[(j+1)%B].push((i+1)%B);
 for(let i=0;i<B;i++){
   let out=append(i).map(j=>j%B);
   if(i===1)out=[3,4];if(i===2)out=[5];
   ck(out.sort().join()===rev[i].sort().join(),"binary stencil");
 }
 const mutual=[];
 for(let i=0;i<B;i++)for(let j of missing[i])if(i<j&&banned[j*B+i])mutual.push(i,j);
 ck(mutual.join()=== [(B-4)/3,(2*B-5)/3].join(),"double missing");
 const k=String(B).length-1,combined=new Uint8Array(B**2);
 let raw,hist;
 for(let s=0;s<k;s++){
   let r=10**s,seen=new Uint8Array(B**2),pow=B**2;
   let freq=new Uint32Array(B); const blocks=new Uint16Array(N);
   for(let i=0;i<N;i++){
     const pair=Math.floor(r*pow/K);
     ck(!seen[pair],"repeat pair");
     blocks[i]=Math.floor(pair/B);freq[blocks[i]]++;seen[pair]=1;combined[pair]++;
     r=r*B%K;
   }
   ck(r===10**s,"exact cube return");
   for(let i=0;i<B**2;i++)if(s===0)ck(seen[i]+banned[i]===1,"aligned missing graph");
   if(s===0){raw=blocks;hist=freq;for(let i=0;i<B;i++)ck(freq[i]===B-2+(i===1),"exact histogram");}
 }
 if(k>=2)for(let n of combined)ck(n===k||n===k-1,"disjoint holes");
 for(let s=0;s<k;s++){
   let r=10**s;const seen=new Set();
   for(let i=0;i<M;i++){const q=r*B;seen.add(Math.floor(q/N));r=q%N;}
   ck(r===10**s&&seen.size===M&&!seen.has(B-1-10**s),"square phase hole");
 }
 const rcode=Uint8Array.from(raw,x=>x%3);
 let d=0;for(let i=0;i<N;i++)d+=+(rcode[i]!==rcode[(i+3*M)%N]);
 ck(d===2*(3*(M-3)-1),"shift discrepancy");
 if(B===1000){
   const freq={};for(let i=0;i<B;i++){let b=basin(i);freq[b]=(freq[b]??0)+1;}
   ck(Object.values(freq).join()=== [1,9,66,9,333,51,174,303,30,24].join(),"basins");
   ck(gcd(3*998+1,N)===1,"binary primitive period");
   const result=(u,v)=>{let idx=[];for(let s=0;s<k;s++){let r=10**s;for(let i=0;i<N;i++){if(Math.floor(r*B**2/K)===u*B+v)idx.push(k*i+s);r=r*B%K;}}return idx;};
   log(JSON.stringify({positions332665:result(332,665),positions665332:result(665,332),basins:freq}));
   const sc=Array.from({length:B},(_,x)=>score(x)),fiber=new Map();
   for(let u of sc)fiber.set(u,(fiber.get(u)??0)+1);
   let cnt=new Map();for(let i=0;i<B;i++)for(let j of missing[i]){let key=[sc[i],sc[j]].join();cnt.set(key,(cnt.get(key)??0)+1);}
   const lost=[...cnt].filter(([key,n])=>key.split(",").map(x=>fiber.get(+x)).reduce((a,b)=>a*b,1)===n).map(([key])=>key).sort();
   ck(lost.join(";")===["0,2187","3,375","81,648","375,1029","1029,1536","2187,2187"].sort().join(";"),"score holes");
 }
}
const cs=Array.from({length:10},(_,x)=>x**3),target=[8,7,5,6,5,4,7,10];
for(let d=1;d<9;d++){
 let cur=new Map([[0,""]]),k=0;
 do {k++;let nxt=new Map();for(let [s,w] of cur)for(let c=0;c<10;c++)if(c!==d&&!nxt.has(s+cs[c]))nxt.set(s+cs[c],w+c);cur=nxt;}
 while(!cur.has(k*cs[d])&&k<11);
 ck(k===target[d-1],"singleton threshold");log("digit "+d+": "+cur.get(k*cs[d]));
}
const a=[182,332,248,225,74,210,1,82,253],n=a.length,b=(1<<n)-1;
for(let i=0;i<n;i++){
 ck(!(a[i]&(1<<i)),"tournament loop");
 for(let j=i+1;j<n;j++)ck(!!(a[i]&(1<<j))!==!!(a[j]&(1<<i)),"orient");
 let mask=1<<i;for(let t=0;t<n;t++)for(let j=0;j<n;j++)if(mask&(1<<j))mask|=a[j];ck(mask===b,"strong");
}
const dp=new Int32Array((b+1)*n);
for(let v=0;v<n;v++)dp[(1<<v)*n+v]=1;
for(let s=1;s<b;s++)for(let v=0;v<n;v++){
 let t=dp[s*n+v];if(t)for(let q=a[v]&~s;q;q&=q-1){let w=31-Math.clz32(q&-q);dp[(s|1<<w)*n+w]+=t;}
}
ck(sum(dp.slice(b*n))===999,"Hamilton count");
log("PASS: exact windows at B=10,100,1000; binary edits, rare scores, shifts, and strong 999 witness.");
})(console.log);
