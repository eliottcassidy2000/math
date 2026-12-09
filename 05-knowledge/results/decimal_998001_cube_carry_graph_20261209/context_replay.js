(function contextReplay(log){
"use strict";
const ck=(ok,msg)=>{if(!ok)throw Error(msg)};
const B=1000,M=B-1,N=M*M,K=N*M,raw=new Uint16Array(N);
let r=1;for(let i=0;i<N;i++){const q=B*r;raw[i]=Math.floor(q/K);r=q%K;}ck(r===1,"period");
function test(array,k,L,p,q,expected){
 for(let t=0;t<L-1;t++)ck(array[(p+t)%N]===array[(q+t)%N],"collision witness");
 ck([array[(p+L-1)%N],array[(q+L-1)%N]].join()===expected.join(),"different next symbols");
 let order=new Int32Array(N),buf=new Int32Array(N),hist=new Int32Array(N);
 for(let x of array)hist[x]++;for(let a=1;a<k;a++)hist[a]+=hist[a-1];
 for(let i=N-1;i>=0;i--)order[--hist[array[i]]]=i;
 let names=Int32Array.from(array),h=1;
 while(2*h<=L){
   hist.fill(0,0,k);
   for(let x of names)hist[x]++;for(let a=1;a<k;a++)hist[a]+=hist[a-1];
   for(let i=N-1;i>=0;i--){let p=order[i]-h;if(p<0)p+=N;buf[--hist[names[p]]]=p;}
   const next=new Int32Array(N);let u=buf[0],v=(u+h)%N,m=1;
   for(let i=1;i<N;i++){let s=buf[i],t=(s+h)%N;if(names[s]!==names[u]||names[t]!==names[v])m++;next[s]=m-1;u=s;v=t;}
   [order,buf]=[buf,order];names=next;k=m;h*=2;
 }
 // The two power-of-two windows overlap or meet, and together cover
 // precisely the requested length. Integer coding is below N^2 < 2^53.
 const used=new Set();
 for(let i=0;i<N;i++){const j=(i+L-h)%N;used.add(names[i]*k+names[j]);}
 ck(used.size===N,"window does not determine phase");
 log(JSON.stringify({length:L,witness:[p,q],differentRaw:[raw[(p+L-1)%N],raw[(q+L-1)%N]],distinct:used.size}));
}
test(Uint8Array.from(raw,d=>d%3),3,12651,296380,299377,[0,1]);
test(Uint8Array.from(raw,d=>+(d===1||d===10||d===100)),2,5876,823129,712314,[0,1]);
log("PASS: exact optimal next-symbol windows for ternary and unit-score projections.");
})(console.log);
