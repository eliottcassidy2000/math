'use strict';
const assert=require('node:assert/strict');
function gfMul(a,b,n,g){
 let out=0;while(b){if(b&1)out^=a;b>>=1;a<<=1;if(a>>n)a^=g;}return out;
}
function pivot(B,x,n){
 for(let i=n-1;i>=0;i--)if(x>>i&1){if(B[i])x^=B[i];else{B[i]=x;return 1;}}
 return 0;
}
for(const [n,poly] of [[4,0x13],[8,0x11b],[16,0x1100b]]){
 const Q=1<<n, m=(a,b)=>gfMul(a,b,n,poly);
 let omega=2;while((m(omega,omega)^omega^1)!==0)omega++;
 assert(omega<Q);
 const basis=[1,omega], piv=Array(n).fill(0);
 for(const b of basis)pivot(piv,b,n);
 for(let i=0;i<n;i++)if(pivot(piv,1<<i,n))basis.push(1<<i);
 assert.equal(basis.length,n);
 const raw=new Uint32Array(Q),field=new Uint32Array(Q);
 for(let i=1;i<Q;i++){const z=i&-i;field[i]=field[i^z]^basis[31-Math.clz32(z)];raw[field[i]]=i;}
 const rot=(x,k)=>{let y=raw[x];k=((k%n)+n)%n;return field[((y<<k)|(y>>(n-k)))&(Q-1)];};
 const defects=[];
 for(let j=0;j<n;j++){
  const C=Array(n).fill(0);let rank=0;
  for(const x of basis)for(const y of basis){
   const v=m(x,rot(y,1))^m(omega,rot(m(rot(x,j),y),-j));
   rank+=pivot(C,v,n);
  }
  defects.push(n-rank);assert(n-rank<=1);
 }
 console.log(n+'-bit width, deficient readings: '+defects.join(','));
}
