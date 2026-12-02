'use strict';
const ok=(p,msg)=>{if(!p)throw Error(msg);};
const w=d=>d===1?2:2**(d-1);
const flip=(L,i)=>(1<<i)|(1<<(L-i));
function height(L,x){let h=1;for(let i=0;i<L;i++)if(x>>i&1)for(let j=i+1;j<=L;j++)if(!(x>>j&1))h+=w(j-i);return h;}
function dp(L,x,cycle){
 const n=L+2,a=n-1,M=1<<n,mask=M-1,v=new Float64Array(M*n);
 const arc=(i,j)=>i===a?!!(x>>j&1):j===a?!(x>>i&1):i<j;
 if(cycle)v[(1<<a)*n+a]=1;else for(let i=0;i<n;i++)v[(1<<i)*n+i]=1;
 for(let s=1;s<M;s++)for(let i=0;i<n;i++)if(v[s*n+i]){
   for(let j=0;j<n;j++)if(!(s&(1<<j))&&arc(i,j))v[(s|(1<<j))*n+j]+=v[s*n+i];
 }
 let r=0;for(let i=0;i<n;i++)if(!cycle||(i!==a&&arc(i,a)))r+=v[mask*n+i];
 return r;
}
const M=15, A=flip(M,7), B=[flip(M,6),flip(M,5)], x=[10517,13069];
const C=[36235,36427,36335,36527];
for(let i=0;i<2;i++)for(let j=0;j<4;j++){
 const b=x[i]^(j&1?A:0)^(j&2?B[i]:0);
 ok(dp(M,b,false)===C[j]+2*i&&height(M,b)===C[j]+2*i,'absolute paths');
 ok(dp(M,b,true)===1,'unique spanning cycle');
}
const bits=(...I)=>I.reduce((s,i)=>s|(1<<i),0);
ok((x[0]^x[1])===bits(3,4,9,11,12),'lower B bridge');
ok((x[0]^x[1]^B[0]^B[1])===bits(3,4,5,6,10,11,12),'upper B bridge');
const coll=(h,sgn)=>h%2===0?h/2:(3*h+sgn)/2;
for(const sign of [-1,1])for(let i=0;i<2;i++){
 const out=C.map(h=>coll(coll(h+2*i,sign),sign));
 const slow=sign===1?i===1:i===0;
 const g=slow?144:432,t=slow?75:225;
 ok(out[1]-out[0]===g&&out[2]-out[0]===t&&out[3]-out[2]===g&&out[3]-out[1]===t,'signed slope exchange');
}
const found=[],store=new Map();
for(let L=5;L<=15;L++){
 const start=found.length;
 for(let a=1;2*a<L;a++)for(let b=1;2*b<L;b++)if(a!==b){
  const c=L-a,e=L-b,A=flip(L,a),B=flip(L,b);
  const free=Array.from({length:L-1},(_,i)=>i+1).filter(i=>![a,b,c,e].includes(i));
  for(let k=0;k<1<<free.length;k++){
   let x=1|(1<<c);
   for(let j=0;j<free.length;j++)if(k>>j&1)x|=1<<free[j];
   const h=height(L,x),g=height(L,x^A)-h,t=height(L,x^B)-h;
   if(g===0||t===0)continue;
   for(let j=0;j<2;j++){
    const z=h+(j?t:0),v=j?-t:t,m=x^(j?B:0),key=(h)=>[g,v,h].join(',');
    for(const y of [z-2,z+2])for(const p of store.get(key(y))??[])found.push([p,[L,a,b,m,z,g,v]]);
    const K=key(z),list=store.get(K)??[];
    list.push([L,a,b,m,z,g,v]);store.set(K,list);
   }
  }
 }
 ok(found.length-start===(L===15?8:0),'exact census at order '+(L+2));
}
ok(found.every(pair=>pair.every(P=>P[0]===15&&P[1]===7&&Math.abs(P[6])===100&&P[5]===192)),'only first-order response pairs');
console.log('Eight exact spanning-cycle/HP checks; signed forks checked; first eight marked baseline matches occur at order 17.');
