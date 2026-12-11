// node singer_unscaled_repunit_prefixes_20261211.js
'use strict';
const gcd=(a,b)=>b?gcd(b,a%b):a;
const mod=(a,p)=>((a%p)+p)%p;
const primeFactors=m=>{const out=[];for(let p=2;p*p<=m;p++)if(m%p===0){out.push(p);while(m%p===0)m/=p;}if(m>1)out.push(m);return out;};
function field(p){
 let f;
 candidates:for(let c=1;c<p;c++)for(let b=0;b<p;b++)for(let a=0;a<p;a++){
  if(Array.from({length:p},(_,x)=>mod(x*x*x+a*x*x+b*x+c,p)).some(v=>v===0))continue;
  f=[c,b,a];break candidates;
 }
 if(!f)throw Error('cubic');
 const digs=v=>[v%p,Math.floor(v/p)%p,Math.floor(v/(p*p))];
 function mult(a,b){a=digs(a);b=digs(b);const t=Array(5).fill(0);for(let i=0;i<3;i++)for(let j=0;j<3;j++)t[i+j]+=a[i]*b[j];
   for(let i=4;i>=3;i--)for(let j=0;j<3;j++)t[i-3+j]-=t[i]*f[j];
   return mod(t[0],p)+p*mod(t[1],p)+p*p*mod(t[2],p);
 }
 function pow(x,k){let y=1;for(;k>0;k=Math.floor(k/2),x=mult(x,x))if(k%2)y=mult(y,x);return y;}
 function trace(x){const a=digs(x),b=digs(pow(x,p)),c=digs(pow(x,p*p));
  if(mod(a[1]+b[1]+c[1],p)||mod(a[2]+b[2]+c[2],p))throw Error('trace');return mod(a[0]+b[0]+c[0],p);}
 return {pow,trace};
}
let checks=0;const examples=[];
for(const p of [2,3,5,7,11,13,17]){
 const {pow,trace}=field(p),n=p*p+p+1,ls=primeFactors(n);
 const h=Array.from({length:p**3-1},(_,i)=>i+1).find(x=>trace(x)===0&&ls.every(l=>pow(x,n/l)>=p));
 if(h===undefined)continue;
 const S=Array.from({length:n},(_,i)=>i).filter(i=>trace(pow(h,i))===0),freq=Array(n).fill(0);
 for(const a of S)for(const b of S)if(a!==b)freq[mod(a-b,n)]++;
 if(S.length!==p+1||freq.slice(1).some(v=>v!==1))throw Error([p,h,S]);
 for(let r=1;r<=6;r++){
   let P=p**r,A=P-1;
   if(p%3===1)while(A%3===0)A/=3;
   if(gcd(A,n)!==1)continue;
   for(let j=0;j<=4;j++){let m=(BigInt(P)**BigInt(j)-1n)/BigInt(A);if(!S.includes(Number((BigInt(A)*m+1n)%BigInt(n))))throw Error('repunit');checks++;}
 }
 examples.push([p,h,S.length]);
}
console.log({examples,checks});
