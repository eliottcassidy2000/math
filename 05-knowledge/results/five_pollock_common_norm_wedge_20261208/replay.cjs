
"use strict";
const eq=(a,b)=>{if(a!==b)throw Error(String(a)+" != "+String(b));};
const P=[x=>x*(x+1n)*(x+2n)/6n,x=>x**3n,x=>x*(2n*x*x+1n)/3n,x=>x*(5n*x*x-5n*x+2n)/2n,x=>x*(9n*x*x-9n*x+2n)/2n];
const repair=(f,c,u,v)=>f(c-u)+f(c+u)+f(c-v)+f(c+v)+f(c)-5n*f(c);
const D=[x=>x+1n,x=>6n*x,x=>4n*x,x=>15n*x-5n,x=>27n*x-9n];
function common(c,u,v){
 const L=90n*(3n*c-1n), centers=[L-1n,L/6n,L/4n,c,10n*c-3n], N=u*u+v*v;
 for(let i=0;i<P.length;i++){
  const C=centers[i],[X,Y]=i===3?[3n*(u+v),3n*(u-v)]:[u,v];if(C<=X||C<=Y||C<=-X||C<=-Y)throw Error("nonpositive index");
  eq(repair(P[i],C,X,Y),L*N);eq(D[i](C)*(X*X+Y*Y),L*N);
  if(i===3){eq((X+Y)/6n,u);eq((X-Y)/6n,v);}
 }
}
for(let u=0n;u<=30n;u++)for(let v=0n;v<=30n;v++)common(181n,u,v);
const F=2n**32n+1n;eq(641n*6700417n,F);eq(1n+65536n**2n,F);eq(20449n**2n+62264n**2n,F);
common(300001n,1n,65536n);common(300001n,20449n,62264n);
for(let r=1n;r<=4n;r++)common(786445n,1n,2n**(2n**(r-1n)));
for(let c=1n;c<=30n;c++){
 const C=[c,3n*c+2n],f=P[0],g=P[2];
 for(let u=0n;u<c;u++)for(let v=0n;v<c;v++){
  eq(f(C[0]+u)+f(C[0]-u)+f(C[1]+v)+f(C[1]-v)-2n*(f(C[0])+f(C[1])),(c+1n)*(u*u+3n*v*v));
  eq(g(c+u)+g(c-u)+g(3n*c+v)+g(3n*c-v)-2n*(g(c)+g(3n*c)),4n*c*(u*u+3n*v*v));
 }
}
const s=[],z=[];for(let p=3;p<20;p++)for(let q=3;q<20;q++){let k=(p-2)*(q-2);if(k<4)s.push([p,q]);if(k===4)z.push([p,q]);}
eq(JSON.stringify(s),"[[3,3],[3,4],[3,5],[4,3],[5,3]]");eq(JSON.stringify(z),"[[3,6],[4,4],[6,3]]");
console.log("PASS: synchronized five-family norm, both sixth-rung points, hexagonal centers, curvature pairs");
