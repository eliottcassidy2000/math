"use strict";
const ck=(x,m)=>{if(!x)throw Error(m)},R=n=>Array.from({length:n},(_,i)=>i),mod=(a,n)=>(a%n+n)%n;
const r=(s,x,q)=>mod(s-x,q);
const step=(x,q)=>{
 for(let i=0;i<4;i++)x=r(16,r(9,x,q),q);
 for(let i=0;i<3;i++)x=r(16,r(25,x,q),q);
 return x;
};
for(let q=2;q<=128;q++)ck(R(q).every(x=>step(x,q)===(x+1)%q),"reflection step");
const isPrime=n=>{if(n<2)return false;for(let p=2;p*p<=n;p++)if(n%p===0)return false;return true;};
const doubles=[];for(let j=1;j<=30;j++)for(let p=(2*j-1)**2+1;p<=((2*j+1)**2)/2;p++)if(isPrime(p))doubles.push(p);
ck(doubles.join()==="2,3,11","same-window doubling");
const q=8,d=7,end=37**2,L=new Float64Array(end+1),squares=new Set(R(d-1).map(i=>((i+1)**2)%d));
for(let p=2;p<=end;p++)if(isPrime(p))for(let n=p;n<=end;n*=p)if(n%q===1)L[n]=Math.log(p)*(n%d===0?1:squares.has(n%d)?0:2);
function W(X){let u=0;for(let n=2;n<=X;n++)u+=L[n]*(1/n-1/X);return u;}
let S=0,K=0,err=0;
for(let j=1;j<=18;j++){
 const a=(2*j-1)**2,b=(2*j+1)**2;
 K+=S*(1/a-1/b);
 for(let n=a+1;n<=b;n++){S+=L[n];K+=L[n]*(1/n-1/b);}
 err=Math.max(err,Math.abs(K-W(b)));
}
ck(err<1e-10,"square-endpoint recurrence");
console.log({coarseRelays:[7,9],bezout:[4,-3],doubles,verifiedModuli:127,lastEndpoint:end,remainderBeforeCenter:K,replayDiscrepancy:err});
