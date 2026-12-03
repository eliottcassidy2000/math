"use strict";
const A=require("node:assert/strict");
const K=Number(typeof process!=="undefined"&&process.argv[2]||25);
const XMAX=2**K, h=1n<<50n, T=15;
const base=new Uint8Array(XMAX+1);
for(let i=2;i*i<=XMAX;i++)if(!base[i])for(let j=i*i;j<=XMAX;j+=i)base[j]=1;
function Fib(n,p){
  if(!n)return [0,1];const [a,b]=Fib(n>>1,p);
  const c=a*((2*b-a+p)%p)%p,d=(a*a+b*b)%p;
  return n&1?[d,(c+d)%p]:[c,d];
}
A.ok(K<=25); // n^2 products and sums are exactly held in binary64 at these sizes.
function atanh(a,b) {
  A.ok(3n*a<=b);
  let u=a,v=b, num=0n;
  for(let j=0;j<T;j++){num+=(2n*h*u)/((2n*BigInt(j)+1n)*v);u*=a*a;v*=b*b;}
  return num;
}
// Tail: 2h/(31*3^31*(1-1/9)) < 1 scaled unit.
A.ok(18n*h < 8n*31n*3n**31n);
const log2=atanh(1n,3n);
function logI(p){
 const k=(31-Math.clz32(p)),q=2**k;
 const lo=BigInt(k)*log2+atanh(BigInt(p-q),BigInt(p+q));
 return [lo,lo+BigInt(16*(k+1))];
}
function score(L){return (Number(L[0])+Number(L[1]))/(2*Number(h));}
const blocks=[];
for(let k=2;k<K;k++){
 const x=2**k;let a=0n,b=0n,up=0n,upU=0n,down=0n,downL=0n,s=0,n=0,u=x,d=x;
 for(let p=x+1+((1-(x+1)%5)+5)%5;p<=2*x;p+=5){
   A.equal(p%5,1);if(base[p])continue;n++;
   const e=Fib((p-1)/5,p)[0]===0?4n:-1n;if(e===4n)s++;
   const [l,r]=logI(p);a+=e*(e>0n?l:r);b+=e*(e>0n?r:l);
   if(a>up){up=a;u=p;}if(b>upU)upU=b;
   if(b<down){down=b;d=p;}if(a<downL)downL=a;
 }
 const block={x,eligible:n,split:s,high:score([up,upU]),low:score([downL,down]),highAt:u,lowAt:d,
   sum:score([a,b]),highNorm:score([up,upU])/Math.sqrt(x),lowNorm:score([downL,down])/Math.sqrt(x),
   minInterval:[String(downL),String(down)],maxInterval:[String(up),String(upU)],certifiedWidth:Math.max(Number(upU-up),Number(down-downL),Number(b-a))/Number(h)};
 const absolute=-downL>upU?-downL:upU;
 A.ok(4n*absolute*absolute<121n*BigInt(x)*h*h);
 A.ok(block.certifiedWidth<1e-4);
 blocks.push(block);
}
console.log(JSON.stringify(blocks));
