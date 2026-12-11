import assert from 'node:assert/strict';
function root(q) {
 let a=0,b=Math.PI/2;for(let j=0;j<60;j++){const u=(a+b)/2;if(2*u*Math.tan(u)>q)b=u;else a=u;}return (a+b)/2;
}
let count=0,maxRoot=0,maxPrefactor=0;
for(const q of [.00025,.0005,.001,.002,.004,.008,.016,.032,.064]){
 const u=root(q),x=u*u, norm=.5+Math.sin(2*u)/(4*u);
 const R=(Math.exp(q)*2*q*Math.cos(u)**2)/((q*q+4*x)*norm);
 const a=Math.abs(x-(q/2-q*q/12+q**3/90-q**4/945))/q**5;
 const b=Math.abs(Math.log(R)-q/3-2*q*q/45)/q**3;
 assert.ok(a<.4);assert.ok(b<.01);
 maxRoot=Math.max(maxRoot,a);maxPrefactor=Math.max(maxPrefactor,b);count++;
}
console.log({count,maxRoot,maxPrefactor});