// node replay.js -- exact checks of the circuit identity, six/twelve/twenty-four
// kernel, reciprocal shuffle, elliptic marker, and explicit Pell family.
"use strict";
const assert=require("node:assert/strict");
const G=(a,b)=>b?G(b,a%b):a;
const units=m=>Array.from({length:m-1},(_,i)=>i+1).filter(a=>G(a,m)===1);
function inv(a,m){
 let h=0;
 for(let i=0;i<m;i++)for(let j=i+1;j<m;j++)h+=+(a*i%m>a*j%m);
 return h;
}
function jacobi(a,n){
 let s=1;a%=n;
 while(a){
  while(!(a&1)){a/=2;if(n%8===3||n%8===5)s=-s;}
  if(a%4===3&&n%4===3)s=-s;
  [a,n]=[n%a,a];
 }
 return n===1?s:0;
}
for(let m=3;m<=46;m++)for(const a of units(m)){
 let E=0,carry=0;
 for(let i=0;i<m;i++){
  E+=(a*i%m-i)**2;
  for(let j=i+1;j<m;j++)carry+=((a*i%m)+(a*(j-i)%m)-(a*j%m))/m;
 }
 assert.equal(carry,inv(a,m));
 assert.equal(3*E,2*m*carry);
 if(m%2)assert.equal((-1)**carry,jacobi(a,m));
}
for(let p=2;p<=30;p++)for(let q=2;q<=30;q++){
 if(G(p,q)===1)assert.equal(4*(p*inv(p,q)+q*inv(q,p)),(p-1)*(q-1)*(p+q-1));
 const Q=p*q,R=Q-1;let E=0;
 for(let i=0;i<p;i++)for(let j=0;j<q;j++){
  const x=i*q+j,y=j*p+i;
  if(x!==R)assert.equal(y,p*x%R);
  E+=(x-y)**2;
 }
 assert.equal(6*E,Q*(p-1)*(q-1)*(Q-1));
}
const chars=[[-3,a=>a%3===1?1:-1],[-4,a=>a%4===1?1:-1],[-8,a=>[1,3].includes(a%8)?1:-1],[-24,a=>[1,5,7,11].includes(a%24)?1:-1]];
const expect={6:[5],12:[28,27],24:[128,162,72,144]};
for(const m of [6,12,24]){
 const u=units(m),f=(a,i)=>2*(a*i%m)-m;
 const g=(a,b)=>Array.from({length:m-1},(_,i)=>f(a,i+1)*f(b,i+1)).reduce((s,v)=>s+v);
 const norms=[];
 for(const [D,chi] of chars)if(m%(-D)===0){
  const y=u.reduce((s,b)=>s+g(1,b)*chi(b),0);
  for(const a of u)assert.equal(u.reduce((s,b)=>s+g(a,b)*chi(b),0),y*chi(a));
  norms.push(3*y/(8*m));
 }
 assert.deepEqual(norms,expect[m]);
}
// Use finite-difference square sums to avoid looping over enormous rows.
const sq=n=>n*(n+1n)*(2n*n+1n)/6n;
for(let v=1n;v<=12n;v++){
 const b=v*(v+1n),D=36n*b*b-3n,u=24n*b*b-1n;
 let X=6n*b,r=1n;
 for(let j=0;j<5;j++){
  assert.equal(X*X-D*r*r,3n); assert.equal(X%6n,0n);assert.equal(r%2n,1n);
  const w=X/6n,p=(v+1n)*r,q=v*r,h=((2n*v*v-1n)*r+1n)/2n+w,V=r*w;
  assert.equal(2n*sq(h+p-1n),sq(h-1n)+sq(h+p+q-1n));
  const P=p*q,d=r*r*(r*r-1n)/12n;
  assert.equal(P*P-V*V,d);
  if(r>2n){
   const x=2n*(P+V), y=(2n*q+r)*x;
   assert.equal(y*y,x*(x*x+r*r*x+4n*d));
   assert.equal(x*(2n*(P-V)),4n*d);
  }
  if(v===1n&&j===1)assert.deepEqual([p,q,h],[382n,191n,474n]);
  [X,r]=[u*X+4n*b*D*r,4n*b*X+u*r];
 }
}
const d0=36n*496225n**2n-3n*288n**4n;
assert(2973881n**2n<d0&&d0<2973882n**2n);
console.log("Carries, inversion reciprocity, rectangle energy, 6/12/24 spectra and Pell witnesses pass.");
