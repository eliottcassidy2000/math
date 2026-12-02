'use strict';
function check(t, m) { if (!t) throw new Error(m); }
const abs=n=>n<0n?-n:n;
const gcd=(a,b)=>b===0n?abs(a):gcd(b,a%b);
function sqrt(n) {
  if(n<0n) return -1n;
  if(n<2n) return n;
  let a=1n<<BigInt(Math.ceil(n.toString(2).length/2)), b=(a+n/a)/2n;
  while(b<a) {a=b;b=(a+n/a)/2n;} return a;
}
const sum=a=>a.reduce((p,q)=>p+q,0n);
const dot=(a,b)=>sum(a.map((x,i)=>x*b[i]));
const parity=n=>(n%2n+2n)%2n;
function selector(e) {
  const [a,b,c,d]=e, D=a*b*c*d;
  if(D<=0n) return null;
  const q=sqrt(D);
  if(q*q!==D) return null;
  for(const sig of [1n,-1n]) {
    const x=-a*b+sig*q,y=a*(a+c);
    let v=[c*x,c*y,-a*x-b*y,0n];
    const g=v.reduce(gcd,0n);v=v.map(x=>x/g);
    check(dot(e,v)===0n&&dot(e,v.map(x=>x*x))===0n,'null vector');
    for(const t of [0n,1n]) {
      let z=v.map(x=>t*x+d);
      if(z.some((x,i)=>parity(x-e[i])!==0n))continue;
      const u=v.map(x=>4n*x-sum(v));
      return {e,z,u};
    }
  }
  return null;
}
function allFactors(n) {
  const p=[];
  for(let d=1n;d*d<=n;d++) if(n%d===0n) {
    p.push(d,-d);if(d*d!==n)p.push(n/d,-n/d);
  }
  return p;
}
function scan(h) {
  for(const A of allFactors(8n*h))for(const B of allFactors(abs(8n*h/A))) {
    const C=-8n*h/(A*B);
    const double=[A+B-C,A+C-B,B+C-A,-A-B-C];
    if(double.some(x=>x===0n||x%2n))continue;
    const e=double.map(x=>x/2n), z=selector(e);
    if(z)return z;
  }
  return null;
}
const F=x=>(x*x*x-x)/6n;
function verify(h,{e,z,u}) {
  for(const t of [0n,4n,11n]) {
    const ax=z.map((x,i)=>(x-e[i])/2n+t*u[i]);
    const base=2n+sum(ax.map(abs))+sum(e.map(abs));
    const X=ax.map(x=>base+x),Y=X.map((x,i)=>x+e[i]);
    check(X.concat(Y).every(x=>x>=2n),'positive indices');
    check(sum(X)===sum(Y)&&dot(X,X)===dot(Y,Y),'matched moments');
    check(sum(Y.map(F))-sum(X.map(F))===h,'matched gap');
  }
}
const found=[];
for(let h=1n;h<=500n;h++) {
  const c=scan(h);
  if(c){check(h%2n===0n,'odd gap');verify(h,c);found.push(Number(h));}
}
for(let k=3n;k<=101n;k+=2n) {
  const k2=k*k,m=(k2+1n)/2n,e=[1n,k2,-m,-m];
  const v=[k2,-1n,k,-k],u=v.map(x=>4n*x-sum(v));
  const h=(k2-1n)**2n*(k2+1n)/32n;
  check(h%2n===0n && sum(e.map(x=>x**3n))===24n*h,'family gap');
  verify(h,{e,z:[1n,1n,1n,1n],u});
}
console.log('All passing h <= 500: '+found.join(', '));

function triple(h){
  for(const a of allFactors(2n*h)) for(const b of allFactors(abs(2n*h/a))) {
    const c=2n*h/(a*b),s=a+b+c,Q=a*a+b*b+c*c,D=2n*Q-s*s,r=sqrt(D);
    if(D>=0n&&r*r===D&&(s+r)%2n===0n)return true;
  }
  return false;
}
let first=2n;
while(first<=2378n && (!scan(first)||triple(first)))first+=2n;
check(first===2378n,'first passing gap without three-site seed');
const X=[32571n,32742n,32462n,32865n,8434326n];
const Y=[32671n,32644n,32444n,32881n,8434326n];
check(sum(X)===sum(Y)&&dot(X,X)===dot(Y,Y),'example moments');
check(sum(X.map(F))===99999999999514041777n&&sum(Y.map(F))===99999999999514044155n,'example heights');
console.log('First split-null gap without a triple seed: '+first+'. Exact five-term example checked.');
