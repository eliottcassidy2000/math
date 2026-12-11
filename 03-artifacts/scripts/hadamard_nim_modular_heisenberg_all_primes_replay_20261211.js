'use strict';
const assert=require('node:assert/strict');
const mod=(x,p)=>(x%p+p)%p;
for(const p of [3,5,7,11,13]){
 const n=p**3,e=(a,b,c)=>a*p*p+b*p+c;
 const coords=Array.from({length:n},(_,i)=>[Math.floor(i/(p*p)),Math.floor(i/p)%p,i%p]);
 const idx=(i,j)=>{const [a,b,c]=coords[i],[x,y,z]=coords[j];return e((a+x)%p,(b+y)%p,(c+z+a*y)%p);};
 const sp=a=>Array.from(a.keys()).filter(i=>a[i]);
 function mul(a,b){
  const c=new Uint16Array(n);
  for(const i of sp(a))for(const j of sp(b)){const k=idx(i,j);c[k]=(c[k]+a[i]*b[j])%p;}
  return c;
 }
 function rank(A){
  let r=0;
  for(let j=0;j<n;j++){
   let i=r;while(i<n&&!A[i][j])i++;if(i===n)continue;
   [A[i],A[r]]=[A[r],A[i]];
   const u=A[r][j];let inv=1;while(inv*u%p!==1)inv++;
   for(let i=r+1;i<n;i++)if(A[i][j]){const f=A[i][j]*inv%p;for(let k=j;k<n;k++)A[i][k]=mod(A[i][k]-f*A[r][k],p);}
   r++;
  }
  return r;
 }
 let beta=0,U;
 for(let b=1;b<p&&!beta;b++){
  const u=new Uint16Array(n);u[0]=mod(-1-b,p);u[e(1,0,0)]=1;u[e(0,1,0)]=b;
  let q=u;for(let k=1;k<p;k++)q=mul(q,u);
  let aug=0;
  for(let i=0;i<n;i+=p){for(let j=1;j<p;j++)assert.equal(q[i+j],q[i]);aug=(aug+q[i])%p;}
  if(aug){beta=b;U=u;}
 }
 assert(beta>0);
 if(p<=5){
  let a=U;const ranks=[];
  for(let k=1;k<=2*p;k++){
   const A=Array.from({length:n},(_,i)=>{const v=new Uint16Array(n);for(const j of sp(a))v[idx(i,j)]=a[j];return v;});
   const r=p*Math.max(2*p-k,0)+p*(p-2)*Math.max(p-k,0);
   assert.equal(rank(A),r);
   a=mul(a,U);
  }
 }
 console.log(p+' : valid coefficient '+beta);
}
