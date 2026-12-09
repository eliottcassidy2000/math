// node replay.js
"use strict";
const assert=require("node:assert/strict");
const gcd=(a,b)=>b?gcd(b,a%b):a;
const sq=n=>n*(n+1n)*(2n*n+1n)/6n;
const R=26n,S=15n,M=195n;
const charts=[
 {A:26n,B:5n,leg:5n,other:12n,hyp:13n,p:39n,q:13n,L:52n,a:12n,prime:601n,J:93652n},
 {A:170n,B:13n,leg:13n,other:84n,hyp:85n,p:51n,q:25n,L:76n,a:60n,prime:28393n,J:520180n},
];
for(const {A,B,leg,other,hyp,p,q,L,a,prime,J} of charts){
 assert.equal(leg*leg+other*other,hyp*hyp);
 assert.equal(M*hyp/leg,p*q);assert.equal(p-q,R);assert.equal(p+q,L);
 assert.equal(2n*sq(a+p-1n),sq(a-1n)+sq(a+p+q-1n));
 assert.equal(B*(R*R-L*L)+A*R*S,0n);
 const d=3n*(A*A-3n*B*B);assert.equal(d,3n*prime);
 for(let j=2n;j*j<=prime;j++)assert(prime%j!==0n);
 assert.equal(d%8n,3n);
 const count=(prime+3n)/4n, base=(prime-3n)/2n;
 assert.equal(2n*count+base,prime);assert.equal(count*2n*(d-9n),base*(d+9n));
 assert.equal((d-9n)**2n+36n*d,(d+9n)**2n);
 const det=2n*A*(R*R+3n*S*S)+12n*B*R*S;assert.equal(det,J);
 for(let r=-8n;r<=8n;r++)for(let s=-8n;s<=8n;s++){
  const h=r*r-3n*s*s,bk=B*r*r+A*r*s;
  const U=A*r+3n*B*s,V=B*s;
  // u=U/A, v=V/A, conic norm square coefficient d/B^2.
  assert.equal(A*A*B*B*h,B*B*(U*U-6n*U*V)-d*V*V);
  assert.equal(B*(bk-B*h),U*V);
 }
}
assert.equal(gcd(charts[0].J,charts[1].J),4n);
assert.equal((13n*76n)**2n+(16n*R)**2n,17n*(5n*52n)**2n);
assert.equal(4n*208n+156n,13n*76n);assert.equal(4n*156n-208n,16n*R); // multiply by 4-i
function order(y,p){let x=1,i=0;do{x=x*y%p;i++;}while(x!==1);return i;}
assert.equal(12*12%29,28);
assert.equal(13*7%29,(5+12*12)%29);
assert.equal(85*26%29,(13+84*12)%29);
assert.deepEqual([order(7,29),order(26,29),order(12,29)],[7,28,4]);
// Same Pell point supports both normalized widths and the square for 1/r.
assert.equal(R*R-3n*S*S,1n);
assert.equal(R+charts[0].A*S/charts[0].B,104n);
console.log("Two exact splits, rational square normal forms, odd unit cycles, complementary Jacobian primes, and K29 quotient replayed.");
