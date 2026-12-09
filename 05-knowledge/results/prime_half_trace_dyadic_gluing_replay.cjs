"use strict";
const ck=(b,m)=>{if(!b)throw Error(m);};
const eq=(a,b,m)=>ck(JSON.stringify(a)===JSON.stringify(b),m+": "+JSON.stringify([a,b]));
const g=(a,b)=>b?g(b,a%b):(a<0n?-a:a);
const f=(a,b)=>{const d=g(a,b);return [a/d,b/d];};
const add=([a,b],[c,d])=>f(a*d+b*c,b*d);
const mul=([a,b],[c,d])=>f(a*c,b*d);
const scale=([a,b],c)=>f(a*c,b);
function logarithm(a,b,M){
 const t=f(a-b,a+b),q=mul(t,t);let p=t,H=[0n,1n];
 for(let j=0;j<M;j++){H=add(H,f(2n*p[0],BigInt(2*j+1)*p[1]));p=mul(p,q);}
 return H;
}
const max=4096, Q=[0,0,0],pi=[0,0,1],w=[0,0,0];let R=0n,base=1n,k=0;
const prime=Array(max+1).fill(true);prime[0]=prime[1]=false;
for(let d=2;d*d<=max;d++)if(prime[d])for(let n=d*d;n<=max;n+=d)prime[n]=false;
for(let n=3;n<=max;n++){
 while(2**(k+1)<=n){k++;R*=4n;base*=4n;}
 const l=add(scale(logarithm(2n,1n,k+2),BigInt(k)),logarithm(BigInt(n),BigInt(2**k),k+2));
 ck(l[0]>l[1],"baseline increment below one");
 const q=(base*l[1])/l[0];
 R+=q;w[n]=Number(q);Q[n]=Number(R/base);pi[n]=pi[n-1]+Number(prime[n]);
 ck(Q[n]-Q[n-1]===0||Q[n]-Q[n-1]===1,"binary baseline");
}
const E=n=>pi[n]-Q[n], B=n=>E(n)-E(Math.floor(n/2)),H=n=>B(2*n)-2*B(n);
for(let n=4;n<=20;n++){
 let r=0;for(let j=0;j<5;j++)r+=2**(4-j)*H(2**j*n);
 eq(r,B(32*n)-32*B(n),"exact telescoping at finite depth");
 const b=E(n)-E(Math.floor(n/2));
 eq(b,B(n),"anchored prefix");
}
const edge=n=>E(n)-E(n-1);
for(let n=4;n<=max/2;n++)eq(H(n)-H(n-1),edge(2*n-1)+edge(2*n)-3*edge(n)+(n%2?0:2*edge(n/2)),"exact signed update");
const gcd=(a,b)=>b?gcd(b,a%b):Math.abs(a);
function haar(a){
 if(a.length===1)return [a[0]];
 const half=a.length/2, l=a.slice(0,half),r=a.slice(half);
 const [L,...ls]=haar(l),[R,...rs]=haar(r);return [L+R,L-R,...ls,...rs];
}
const cols=Array.from({length:4},(_,j)=>haar(Array.from({length:4},(_,i)=>+(i===j))));
let minor=0;
for(let i=0;i<4;i++)for(let j=i+1;j<4;j++)
 for(let k=0;k<4;k++)for(let l=k+1;l<4;l++)minor=gcd(minor,cols[i][k]*cols[j][l]-cols[i][l]*cols[j][k]);
eq(minor,1,"two units for Haar length four");
for(let k=1;k<=3;k++){
 const m=2**k,out=new Set();
 for(let i=0;i<m**4;i++){let q=i,a=[];for(let j=0;j<4;j++){a.push(q%m);q=Math.floor(q/m);}
  out.add(haar(a).map(x=>(x%m+m)%m).join(","));
 }
 eq(m**4/out.size,2**(4-2**(2-Math.min(k,2))),"Haar kernel loss");
}
console.log("PASS: rational baseline word, finite dyadic inverse, and exact Haar ambiguity.");
console.log([16,32,64,128,256,512,1024,2048].map(n=>[n,pi[n],Q[n],E(n),H(n)]));
