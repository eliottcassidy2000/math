"use strict";
const E=require("node:assert/strict");
function standard(d){
 const N=d*d+1,a=Array(N).fill(0n);
 function edge(i,j){a[i]|=1n<<BigInt(j);a[j]|=1n<<BigInt(i);}
 if(d===3){
  const x=[];for(let i=0;i<5;i++)for(let j=i+1;j<5;j++)x.push(1<<i|1<<j);
  for(let i=0;i<N;i++)for(let j=i+1;j<N;j++)if(!(x[i]&x[j]))edge(i,j);
 } else {
  for(let i=0;i<5;i++)for(let j=0;j<5;j++){
   edge(5*i+j,5*i+(j+1)%5);edge(25+5*i+j,25+5*i+(j+2)%5);
   for(let k=0;k<5;k++)edge(5*i+j,25+5*k+(j+i*k)%5);
  }
 }
 return a;
}
function basis(xs){
 const D=new Map();for(let x of xs){while(x){const hi=x.toString(2).length-1;if(!D.has(hi)){D.set(hi,x);break;}x^=D.get(hi);}}return [...D.values()];
}
function pc(x){x-=x>>>1&0x55555555;x=(x&0x33333333)+(x>>>2&0x33333333);return ((x+(x>>>4)&0xf0f0f0f)*0x1010101)>>>24;}
function wt(x){return pc(Number(x&0x3ffffffn))+pc(Number(x>>26n));}
function stats(d){
 const a=standard(d),N=a.length, id=a.map((x,i)=>x^1n<<BigInt(i));
 for(let i=0;i<N;i++)for(let j=0;j<N;j++){
  let n=wt(a[i]&a[j]);E.equal(n,i===j?d:1-Number(a[i]>>BigInt(j)&1n));
 }
 const U=basis(a),r=U.length;let z=0n,minO=100,minE=100,cntO=0;
 for(let i=1;i<1<<r;i++){
  const t=i&-i;z^=U[31-Math.clz32(t)];const p=wt(z);
  if(p&1){if(p<minO){minO=p;cntO=0;}if(p===minO)cntO++;}
  else minE=Math.min(minE,p);
 }
 function restrict(a,del){const mask=((1n<<BigInt(N))-1n)^del;return basis(a.filter((x,i)=>!(del>>BigInt(i)&1n)).map(x=>x&mask)).length;}
 const br=basis(id).length;
 for(const S of a){E.equal(restrict(a,S),r-2);E.equal(restrict(id,S),br);}
 E.equal(minO,d);E.equal(cntO,N);E.equal(minE>=d+1,true);E.equal(r+br,N+1);
 return {N,d,r,br,minO,minE,cntO};
}
function h(a){const n=a.length,all=(1<<n)-1,T=new Uint32Array(n*(all+1));for(let i=0;i<n;i++)T[(1<<i)*n+i]=1;
 for(let s=1;s<=all;s++)for(let j=0;j<n;j++)if(s>>j&1&&T[s*n+j]){let ys=a[j]&(all^s);while(ys){let t=ys&-ys;ys^=t;T[(s|t)*n+(31-Math.clz32(t))]+=T[s*n+j];}}
 return a.reduce((z,x,i)=>z+T[all*n+i],0);
}
E.equal(h([124,417,42,258,142,280,318,109,149]),1729);
E.equal(h([92,205,176,36,170,451,28,329,95]),1731);
console.log(JSON.stringify([stats(3),stats(7)],null,2));