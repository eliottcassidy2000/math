const assert=require('node:assert/strict');
const max=4*65536, prime=Array(max+1).fill(true);prime[0]=prime[1]=false;
for(let p=2;p*p<=max;p++)if(prime[p])for(let j=p*p;j<=max;j+=p)prime[j]=false;
function leg(n,p){let z=0;while(n){n=Math.floor(n/p);z+=n;}return z;}
for(const L of [2,4]){
 let approx=0;for(let a=1;a<=10001;a+=2){
   let v=1;while((L*v-1)%a)v++;
   approx+=1/(a*v);
 }
 const predicted=L===2?2*Math.log(2):6*Math.log(2)-1.5*Math.log(3)-Math.PI/(2*Math.sqrt(3));
 assert(Math.abs(approx-predicted)<1e-3);
 for(const Q of [64,256,1024,4096,16384,65536]){
   const M=L*Q;let z=0;
   for(let p=2;p<=M;p++)if(prime[p]){
     let d=Infinity;
     for(let k=Q;k<M;k+=Q)d=Math.min(d,leg(M,p)-leg(k,p)-leg(M-k,p));
     z+=d*Math.log(p);
   }
   console.log(L,Q,(z/Q).toFixed(7),predicted.toFixed(7));
 }
}