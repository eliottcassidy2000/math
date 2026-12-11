import assert from "node:assert/strict";
function formula(c,l,q){
 const k=Math.sqrt(2*l),D=(k+q*q/k)*Math.sinh(k*c)+2*q*Math.cosh(k*c);
 return (1-2*q*Math.exp(q*c)/D)/(l-q*q/2);
}
function discrete(c,l,q,m){
 const h=c/m,h2=h*h,diag=1+l*h2,left=Math.exp(-q*h);
 let a=diag-.5*left,b=h2;
 for(let i=1;i<=m;i++){
  const v=diag-(i===m?.5*left:0),z=h2*Math.exp(-q*h*i);
  b=z+.5*b/a;a=v-.25/a;
 }
 return Math.exp(q*c)*b/a;
}
let test=0,worst=0;
for(const c of [.4,1,2,4])for(const l of [.4,1,2])for(const q of [0,.1,.35,.75]){
 const z=formula(c,l,q),e1=Math.abs(z-discrete(c,l,q,100)),e2=Math.abs(z-discrete(c,l,q,4000));
 assert.ok(e2<7e-4);if(q)assert.ok(e2<=.04*e1+1e-8);
 worst=Math.max(worst,e2);test++;
}
console.log({test,worst});