import assert from 'node:assert/strict';
const a=x=>Math.asin(Math.sqrt(x));
const g=(x,r)=>r*r*(1-x)/(r*r+(1-r*r)*x);
let N=1,D=1;
for(let m=2;m<=40;m++){
 N*=m===2?3:2*m-1;D*=2*(m-1);
 const x=1/N,y=1-D/N,r=1/(2*m-2);
 if(m>=5){
  const B=1-(1-y)*(1+3*r),u=(N-D)/D;
  assert.ok(a(B)+a(g(B,r))<a(y));
  assert.ok((1-5*r+3*r*r)*u*u+(1-9*r+15*r*r-9*r**3)*u-r*(2-3*r)**2>0);
 }
 if(m===3)assert.ok(2*a(3/15)<a(x)+a(y));
 if(m===4)assert.ok(2*a(18/105)<a(x)+a(y));
 const plus=x*y,minus=(1-x)*(1-y),z=Math.sqrt(plus*minus);
 const R=1-plus-minus+2*z, theta=.5*Math.log(minus/plus),v=2*z/R;
 if(m<=7)console.log({m,N,D,R,C:(m===2?N:2*N)/((Math.exp(theta)-1)*Math.sqrt(2*Math.PI*v))});
}