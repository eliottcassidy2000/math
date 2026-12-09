"use strict";
const assert=(x,m)=>{if(!x)throw Error(m)};
const h=t=>t>0?Math.exp(-t/2)*(-Math.expm1(-t)):0;
function K(l,g){const u=l*l-l**1.5*Math.cos(g*Math.log(l)),v=-(l**1.5)*Math.sin(g*Math.log(l));
 const a=.75-g*g,b=2*g;return [(u*a+v*b)/(a*a+b*b),(v*a-u*b)/(a*a+b*b)]}
const rows=[];
for(const l of [25/24,4/3,2,3]){
 const t=Math.log(3*(l+1)/l), exact=l*l*h(t)-l**1.5*h(t+Math.log(l));
 const simple=2/3*(l*l-l)*Math.sqrt(l/(3*(l+1)));
 assert(Math.abs(exact-simple)<1e-12,'positive lobe');
 let z=0,norm=0,step=.002,T=200;
 for(let i=0;i<T/step;i++){const g=(i+.5)*step,[a,b]=K(l,g);z+=(a*Math.cos(g*t)-b*Math.sin(g*t))*step/Math.PI;norm+=Math.hypot(a,b)*step/Math.PI}
 const tail=(l*l+l**1.5)/(Math.PI*T);
 assert(Math.abs(z-exact)<tail+1e-5,'Fourier convention check');
 rows.push({l,t,exact,truncatedIntegral:z,tail,absoluteMassLowerEstimate:norm})
}
let squareChecks=0;for(let n=1;n<=200;n++){
 const X=n*n+3*n/2,m=Math.floor(Math.sqrt(X));
 const closed=m*X-m*(m+1)*(2*m+1)/6;
 let s=0;for(let a=1;a*a<=X;a++)s+=X-a*a;
 assert(s===closed,'square lattice ramp');squareChecks++;
}
console.log(JSON.stringify({rows,squareChecks}));