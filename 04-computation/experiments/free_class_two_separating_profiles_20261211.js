// node free_class_two_separating_profiles_20261211.js
'use strict';
const p=3,m=x=>(x%p+p)%p,inv2=2;
function all(n){return Array.from({length:p**n},(_,i)=>Array.from({length:n},()=>{let a=i%p;i=(i-a)/p;return a;}));}
function test(h,kind,num){
 const P=[];for(let i=0;i<h;i++)for(let j=i+1;j<h;j++)P.push([i,j]);const z=P.length;
 const X=all(h),Z=all(z),z0=Z[0],x0=X[0],E=[z0,...P.map((_,j)=>Z[p**j])];
 function f(x,c){
  if(kind===2)return c;
  if(kind===4)return [m(P.reduce((s,[i,j],l)=>s+c[l]*x[i]*x[j],0))];
  const out=Array(num).fill(0);
  for(let j=0;j<z;j++){const b=Math.floor(j/(h+1)),at=j%(h+1);out[b]=m(out[b]+c[j]*(at===h?1:x[at]));}
  return out;
 }
 function check(a,c,x,t){
  const y=x.map((v,i)=>m(a[i]+v)),d=t.map((v,l)=>{let [i,j]=P[l];return m(v+c[l]+inv2*(a[i]*x[j]-a[j]*x[i]));});
  return f(y,d).join()!==f(x,t).join();
 }
 let tests=0;
 for(const a of X)for(const c of Z)if(a.some(Boolean)||c.some(Boolean)){
  let ok=false;
  if(kind===2)ok=X.some(x=>check(a,c,x,z0));
  else if(!a.some(Boolean))ok=X.some(x=>check(a,c,x,z0));
  else if(kind===3)ok=E.some(t=>check(a,c,x0,t));
  else{
   outer:for(const x of X)for(const t of E)if(check(a,c,x,t)){ok=true;break outer;}
  }
  if(!ok)throw Error([h,kind,num,a,c]);tests++;
 }
 return [h,kind,num,tests];
}
console.log([test(2,2,1),test(3,2,3),test(3,3,1),test(4,3,2),test(4,4,1)]);
