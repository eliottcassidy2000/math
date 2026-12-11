import assert from "node:assert/strict";
function marks(a,s,N){
 const k=Math.sqrt(.25+2*s), pi=Math.PI;
 const doneD=k/Math.tanh(a*k)-.5/Math.tanh(a/2);
 const doneP=2*Math.log((2*k*Math.sinh(a/2))/Math.sinh(a*k));
 let partD=0,partP=0;
 for(let j=1;j<=N;j++){
  const c=(pi*j/a)**2, l=(c+.25)/2;
  partD+=(2/a)*c/(c+.25)*s/(l+s);
  partP-=2*Math.log1p(s/l);
 }
 assert.ok(doneD>=partD-1e-12&&doneD-partD<=4*a*s/(pi*pi*N)+1e-12);
 assert.ok(partP>=doneP-1e-12&&partP-doneP<=4*a*a*s/(pi*pi*N)+1e-12);
 return {doneD,doneP};
}
let n=0;
for(const a of [.125,.5,1,2,4,10])for(const b of [.25,1,3,7])
 for(const s of [0,.02,.3,1,10])for(const t of [0,.2,2]){
  const {doneD:A,doneP:P}=marks(a,s,4000);
  const {doneD:B,doneP:Q}=marks(b,t,4000);
  const k=Math.sqrt(.25+2*s),l=Math.sqrt(.25+2*t);
  const r=.5/Math.tanh(a/2)+.5/Math.tanh(b/2);
  const v=.1;
  const x=Math.exp(P+Q)*(r/(r+A+B+v))**3;
  const H=(k,l,v)=>2*(k/Math.sinh(a*k))**2*(l/Math.sinh(b*l))**2/(k/Math.tanh(a*k)+l/Math.tanh(b*l)+v)**3;
  assert.ok(Math.abs(x-H(k,l,v)/H(.5,.5,0))<2e-14);
  n++;
 }
console.log({checks:n});