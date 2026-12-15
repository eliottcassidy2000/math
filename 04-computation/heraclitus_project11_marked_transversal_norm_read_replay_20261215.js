'use strict';
function assert(c,m){if(!c)throw Error(m);}
function field(p,N,rel){
 const q=p**N,mod=x=>((x%p)+p)%p;
 const vec=x=>Array.from({length:N},(_,i)=>Math.floor(x/p**i)%p);
 const num=a=>a.reduce((s,x,i)=>s+mod(x)*p**i,0);
 const add=(x,y)=>num(vec(x).map((v,i)=>v+vec(y)[i]));
 const neg=x=>num(vec(x).map(v=>-v)),sub=(x,y)=>add(x,neg(y));
 const mul=(x,y)=>{const a=vec(x),b=vec(y),s=Array(2*N-1).fill(0);
   for(let i=0;i<N;i++)for(let j=0;j<N;j++)s[i+j]+=a[i]*b[j];
   for(let i=2*N-2;i>=N;i--)for(let j=0;j<N;j++)s[i-N+j]-=s[i]*rel[j];
   return num(s.slice(0,N));};
 const inv=x=>{for(let j=1;j<q;j++)if(mul(x,j)===1)return j;throw Error('not a unit');};
 return {q,add,neg,sub,mul,inv};
}
function exact(F,linear){
 const {q,add,neg,sub,mul,inv}=F,theta=2,same=[],fake=[];
 let con;
 outer:for(let a=0;a<q;a++)for(let b=1;b<q;b++){
  if(Array.from({length:q},(_,x)=>x).some(x=>add(add(mul(x,x),mul(a,x)),b)===0))continue;
  con=[a,b];break outer;
 }
 assert(con,'irreducible quadratic');
 const [c,d]=con;
 const norm=(u,v)=>add(sub(mul(u,u),mul(c,mul(u,v))),mul(d,mul(v,v)));
 for(let a0=1;a0<q;a0++)for(let a1=1;a1<q;a1++){
   const D=add(mul(theta,a0),mul(sub(1,theta),a1));if(!D)continue;
   const t=mul(mul(theta,a0),inv(D));const a2=mul(a0,sub(1,t));const a2real=mul(a2,inv(sub(1,theta)));
   for(let b0=0;b0<q;b0++)for(let b1=0;b1<q;b1++){
     const b2=add(mul(sub(1,t),b0),mul(t,b1));
     assert(mul(theta,a2real)===mul(t,a1),'transverse intersection');
     const z=[a0,a1,a2real,b0,b1,b2], yes=a0===a1&&b0===b1;
     (yes?same:fake).push(z);
     assert((norm(sub(a1,a0),sub(b1,b0))===0)===yes,'quadratic decoder');
   }
 }
 let linearCount=null;
 if(linear){
  linearCount=0;const sum=(w,x)=>w.reduce((s,v,i)=>add(s,mul(v,x[i])),0);
  for(let i=0;i<q**6;i++){
    const w=Array.from({length:6},(_,j)=>Math.floor(i/q**j)%q);
    const seen=new Set(same.map(x=>sum(w,x)));
    if(fake.every(x=>!seen.has(sum(w,x))))linearCount++;
  }
  assert(linearCount===(q===4?36:0),'all linear probes');
 }
 return {q,marks:same.length,false:fake.length,con,linearCount};
}
const r=[exact(field(2,2,[1,1]),true),exact(field(5,1,[0]),true),exact(field(7,1,[0]),false),exact(field(2,3,[1,1,0]),false),exact(field(3,2,[1,0]),false),exact(field(11,1,[0]),false)];
for(let m=1;m<=4;m++)for(let p of [2,3,5]){
 const N=p**m,D=p**(2*m-1),a=p===2?1:0,b=1+(p===5), f=(x,y)=>x*x-a*x*y+b*y*y;
 
 for(let i=0;i<N;i++)for(let j=0;j<N;j++){
   assert((f(i,j)%D===0)===(i===0&&j===0),'sharp lifted norm');
 }
 if(m>=2)assert(f(p**(m-1),0)%(D/p)===0,'precision threshold');
}
console.log(JSON.stringify(r));
