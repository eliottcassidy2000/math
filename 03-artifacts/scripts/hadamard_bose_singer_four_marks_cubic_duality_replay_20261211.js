'use strict';
const mod=(x,p)=>(x%p+p)%p;
const prime=x=>x>=2&&Array.from({length:Math.max(0,Math.floor(Math.sqrt(x))-1)},(_,j)=>j+2).every(d=>x%d);
function fac(n){const F=[];for(let d=2;d*d<=n;d++)if(n%d===0){F.push(d);while(n%d===0)n/=d;}if(n>1)F.push(n);return F;}
function mul(a,b,p){let c=Array(5).fill(0);for(let i=0;i<3;i++)for(let j=0;j<3;j++)c[i+j]+=a[i]*b[j];for(let k=4;k>=3;k--){c[k-3]+=c[k];c[k-2]-=c[k];}
 return c.slice(0,3).map(x=>mod(x,p));}
function pow(e,p){let s=[1,0,0],x=[0,1,0];while(e){if(e%2)s=mul(s,x,p);x=mul(x,x,p);e=Math.floor(e/2);}return s;}
const stats=[0,0,0,0],sing=[],bose=[];
for(let p=3;p<=1000;p++)if(prime(p)&&p!==31){
 const H=Array.from({length:p},(_,v)=>mod(v**3+v-1,p));
 const rs=H.filter(x=>x===0).length;
 const R=Array.from({length:p},(_,v)=>mod(v**3-4*v*v+3*v-1,p));
 if(rs!==R.filter(x=>x===0).length)throw Error("cubic transform");
 const sq=new Set(Array.from({length:p},(_,i)=>i*i%p));
 for(let n=0;n<p;n++)if(!R[n]){
  if(mod((1-4*n)-mod(n-1,p)**4*mod(-3*n*n+8*n+4,p),p))throw Error("discriminant");
  if((!sq.has(mod(1-4*n,p)))!==(rs===1))throw Error("wrong Frobenius");
 }
 stats[rs]++;
 if(rs===1&&p%3!==1){
   const v=H.indexOf(0);
   if(v===0)throw Error("zero root");
   function pm(e){let s=[1,0],x=[0,1];
    const mul=([a,b],[c,d])=>[mod(a*c-b*d*(v*v+1),p),mod(a*d+b*c-b*d*v,p)];
    while(e){if(e%2)s=mul(s,x);x=mul(x,x);e=Math.floor(e/2);}return s;
   }
   const N=p*p-1;
   if(fac(N).every(l=>String(pm(N/l))!=="1,0"))bose.push(p);
 }
 if(rs===0&&p%3===2){
  let N=p*p+p+1,z=pow(N,p);
  if(String(z)!=="1,0,0")throw Error("norm");
  if(fac(N).every(l=>String(pow(N/l,p))!=="1,0,0"))sing.push(p);
 }
}
console.log({stats,sing,bose});
