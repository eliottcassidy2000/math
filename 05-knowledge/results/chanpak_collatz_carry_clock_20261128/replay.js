"use strict";
const assert=require("node:assert/strict");
function f(n){
 let p=0n,z=0n;
 for(const t of n.toString(2)){
   if(t==="0")z+=p+p%2n;
   p=2n*p+BigInt(t);
 }
 return z;
}
function val(n) {
 assert(n>0n);
 let d=0n; while(n%2n===0n){d++;n/=2n;}
 return d;
}
const odd=n=>n>>val(n), bit=b=>BigInt(b), mod=(a,m)=>(a%m+m)%m;
function L(a,b){return 140n+1280n*a*b+287n*a+353n*b+29n*(f(a)+f(b));}
function J(n,v){return L(n,v-1n)-L(n-1n,v);}
for(let n=1n;n<=4096n;n++){
 const r=odd(n);
 assert.equal(f(n)-f(n-1n),n-(3n*r-1n)/2n+bit(n%2n===0n)-bit(r%4n===3n));
}
let transported=0;
for(let i=1n;i<=36n;i++)for(let l=1n;l<=18n;l++){
 const n=4n*i,v=4n*l,d=val(n+v),s=val(n)<val(v)?val(n):val(v);
 let x=n,y=v;
 const e=bit(odd(v)%4n===3n)-bit(odd(n)%4n===3n);
 for(let j=0n;j<s;j++){
   assert.equal(J(x,y),1251n*(3n**j*(v-n)/2n**j)-66n+87n*3n**j*(odd(v)-odd(n))/2n+29n*(-1n)**j*e);
   assert.equal(x+y,(n+v)*3n**j/2n**j);
   assert.equal(val(x+y),d-j);
   x=3n*x/2n; y=3n*y/2n; transported++;
 }
}
for(const [a,b,d,e] of [[4n,203n,4n,3n],[2n,381n,7n,6n]]){
 assert.equal(L(a,b),1113467n); assert.equal(val(a+b+1n),d);
 let m=a+b;
 for(let j=1n;j<d;j++){assert.equal(val(3n*m+1n),1n);m=(3n*m+1n)/2n;}
 assert.equal(val(3n*m+1n),e);
}
function root(n){
 let lo=0n,hi=1n << ((BigInt(n.toString(2).length)+1n)/2n);
 while(hi-lo>1n){const m=(lo+hi)/2n;if(m*m<=n)lo=m;else hi=m;}
 return lo;
}
function exitResidue(d,e){
 const M=2n**e, rhs=1n+2n**(e-1n), c=3n**d%M;
 // Lift the unique odd class one bit at a time.
 let k=1n;
 for(let j=1n;j<e;j++)if(mod(c*k-rhs,2n**(j+1n))!==0n)k+=2n**j;
 assert.equal(mod(c*k-rhs,M),0n);
 return k;
}
function select(h,e){
 const N=root(h**3n), p=BigInt(N.toString(2).length-1)/6n-26n,
   X=1n<<BigInt(N.toString(2).length-1),d=p-e,D=2n**d,P=2n**p;
 assert(d>=2n);
 const phase=D*exitResidue(d,e)-1n,A=2560n,B=603n,C=735n;
 const disc=4n*(A*(2n*N-280n)+B*C);
 const peak=m=>(A*m+B+C)**2n>=disc;
 const m0=(root(disc)-B-C)/A;
 let m=m0+mod(phase-m0,P);
 if(!peak(m))m+=P;
 assert(peak(m)&&!peak(m-P));m+=P;
 let hi=(A*m+B-C)/(2n*A), lo=hi-root(P*(root(X)+1n))-1n;
 const read=a=>L(a,m-a);
 assert(lo>0n&&m>hi&&read(lo)<=N&&read(hi)>N);
 while(hi-lo>1n){const a=(lo+hi)/2n;if(read(a)>N)hi=a;else lo=a;}
 const lower=read(hi);
 assert.equal(val(m+1n),d);
 assert.equal(val(3n**d*odd(m+1n)-1n)+1n,e);
 assert(lower**2n>h**3n);
 return (lower+3n)**2n<(h+1n)**3n;
}
let shells=0,retries=0,seed=7n;
function parent(p){
 let h=0n;
 for(let i=0n;i<p;i+=64n){
   seed=(6364136223846793005n*seed+1442695040888963407n)%(2n**64n);
   h=2n**64n*h+seed;
 }
 return 2n**p+((h%(2n**p))|1n);
}
for(const p of [704n,768n,832n,896n]){
 for(const e of [2n,3n,5n,11n,17n,25n,39n]) {
   let t=0;
   while(t<16&&!select(parent(p),e)){t++;retries++;}
   if(t===16)throw Error("no shell at "+p+", "+e);
   shells++;
 }
}
console.log({increments:4096,transported,strictShellWitnesses:shells,retries});