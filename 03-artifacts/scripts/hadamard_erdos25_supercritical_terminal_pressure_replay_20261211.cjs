const assert=require("node:assert/strict");
// A homogeneous finite branching proxy, not a fresh-prime construction.
const mu=1.5, phi=s=>((1+3*s)/4)**2;
function recursion(h,tau){
 let w=0,diff=1;
 for(let d=h-1;d>=0;d--){
  const t=tau(d),q=1-t;
  diff*=q*(mu-(9/16)*(2*w+diff));
  w=t+q*(mu*w-(9/16)*w*w);
 }
 return [1-w,1-w-diff,diff];
}
// Independently enumerate all subsets of the potential active positions of a
// binary tree, using exact weighted transitions of Z_d as a count variable.
function forward(h,tau){
 let v=[0,1];
 for(let d=0;d<h;d++){
  let u=Array(2*v.length-1).fill(0);
  for(let z=0;z<v.length;z++)if(v[z]){
   let p=.25**(2*z),w=(1-tau(d))**z*v[z];
   for(let n=0;n<=2*z;n++){
    u[n]+=w*p;p*=3*(2*z-n)/(n+1);
   }
  }
  v=u;
 }
 return [v.reduce((a,b)=>a+b,0),v[0],v.slice(1).reduce((a,b)=>a+b,0)];
}
const tails=[d=>0,d=>1/(4*(d+1)*mu**d),d=>1/(4*(d+1)**2*mu**d)];
let checks=0;
for(const t of tails)for(let h=0;h<=6;h++){
 const a=recursion(h,t),b=forward(h,t);
 assert(a.every((x,i)=>Math.abs(x-b[i])<1e-12));checks++;
}
const limits= [8,32,128,512].map(h=>[h,...tails.map(t=>recursion(h,t)[2])]);
console.log({checks,limits});
