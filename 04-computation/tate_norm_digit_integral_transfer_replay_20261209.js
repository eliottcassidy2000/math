
const assert=(v)=>{if(!v)throw Error("certificate failed");};
const prime=p=>{if(p<2)return false;for(let d=2;d*d<=p;d++)if(p%d===0)return false;return true;};
const primes=Array.from({length:500},(_,i)=>i+2).filter(prime);
const divs=n=>Array.from({length:n},(_,i)=>i+1).filter(d=>n%d===0);
const sig=n=>divs(n).reduce((s,a)=>s+a,0);
function mu(n){let a=1;for(let p=2;p<=n;p++)if(n%p===0){n/=p;if(n%p===0)return 0;a=-a;}return a}
const gcd=(a,b)=>{while(b)[a,b]=[b,a%b];return a;};
function orbit(n){const seen=new Map(),a=[];while(!seen.has(n)){seen.set(n,a.length);a.push(n);n=String(n).split("").reduce((r,x)=>r+(+x)**3,0);}return [a,seen.get(n)];}
function count(p,A,B){const sq=new Set();for(let x=1;x<p;x++)sq.add(x*x%p);
 let n=1,z=0;for(let x=0;x<p;x++){let t=(x*(x*x+A*x+B)%p+p)%p;if(t===0){n++;z++}else if(sq.has(t))n+=2;}return [n,z+1];
}
function val(n,p){let v=0;while(n%p===0n){n/=p;v++;}return v;}
const numbers=[1,2,4,24,88,288], W=[];
for(const d of numbers){
 const terms=divs(d).map(j=>[j,mu(j)*sig(d/j)]).filter(([,w])=>w);
 assert(terms.reduce((s,[j,w])=>s+j*w,0)===1);
 for(let M=1;M<=5*d+35;M++) {
  const direct=divs(d).filter(g=>gcd(d/g,M)===1).reduce((s,g)=>s+g,0);
  const fromNorm=terms.filter(([j])=>M%j===0).reduce((s,[j,w])=>s+w,0);
  assert(direct===fromNorm);
 }
 W.push([d,terms,orbit(d)]);
}
for(let n=3;n<=2916;n+=3){let [a,k]=orbit(n);assert(a.length===k+1&&a[k]===153);}
const curves=[];
for(const t of [24,88,288]){
 const s=t+1,A=t-1,B=-t,C=-2*A,D=s*s;
 const T=BigInt(t),S=T+1n,D1=16n*T*T*S*S,D2=256n*T*S**4n;
 let ptab=[];
 for(const p of primes)if(p>2&&t*s%p){
  let e=count(p,A,B),q=count(p,C,D);assert(e[0]===q[0]);
  assert(e[1]===4&&[2,4].includes(q[1]));
  if(p<=31)ptab.push([p,p+1-e[0],q[1]]);
 }
 let bad=[];
 for(const p of primes)if(p>2&&t*s%p===0)bad.push([p,val(D1,BigInt(p)),val(D2,BigInt(p))]);
 curves.push([t,ptab,bad]);
}

const sumPower=(n,k)=>String(n).split("").reduce((a,x)=>a+Number(x)**k,0);
const repdigits=[];for(let a=1;a<=9;a++)for(let b=1;b<=9;b++){const k=a*a+b*b;if((k&(k-1))===0)repdigits.push(10*a+b);}
assert(repdigits.join()==="11,22,44,88");
assert(sumPower(24,3)*4===288&&24+3*88===288&&2*9*16===288);
for(let l of [2n,3n,5n,7n,11n])for(let r=1n;r<=14n;r++){
 let weighted=1n+l**r,sites=l**r+1n;
 for(let j=1n;j<r;j++){weighted+=(l-1n)*l**(j-1n);sites+=(l-1n)*l**(r-j-1n);}
 assert(weighted===sites&&sites===(l+1n)*l**(r-1n));
}
function onCurve(x,y,A,B){return y*y===x*(x*x+A*x+B);}
function doubleXIs(x,y,B,target){return y!==0n&&(x*x-B)**2n===4n*y*y*target;}
for(const [t,m] of [[24n,5n],[288n,17n]]){
 let x=1n+m,y=m*x;assert(onCurve(x,y,t-1n,-t)&&doubleXIs(x,y,-t,1n));
}
for(const t of [24n,88n,288n,8n]){
 let s=t+1n,C=-2n*(t-1n),B=s*s;assert(onCurve(s,2n*s,C,B)&&doubleXIs(s,2n*s,B,0n));
}
assert(onCurve(3n,12n,-14n,81n)&&doubleXIs(3n,12n,81n,9n));
// An independent affine check of the generic isogeny transformation at a torsion point.
for(const [t,m] of [[24n,5n],[288n,17n]]){
 const A=t-1n,B=-t,x=1n+m,y=m*x;
 assert(B%x===0n&&(y*B)%(x*x)===0n);
 const X=x+A+B/x,Y=y-y*B/(x*x);
 assert(onCurve(X,Y,-2n*A,A*A-4n*B));
}
assert(JSON.stringify(curves.map(x=>x[2]))==="[[[3,2,1],[5,4,8]],[[11,2,1],[89,2,4]],[[3,4,2],[17,4,8]]]");


for(const [t,p,u,v] of [[24n,3n,8,7],[24n,5n,10,14],[88n,89n,8,10],[288n,17n,10,14]]){
 const s=t+1n,D1=16n*t*t*s*s,D2=256n*t*s**4n;
 const c41=16n*(t*t+t+1n),c42=16n*(t*t-14n*t+1n);
 assert(val(p**6n*D1,p)===u&&val(p**6n*D2,p)===v);
 assert(val(p*p*c41,p)===2&&val(p*p*c42,p)===2);
}
console.log(JSON.stringify({weightsAndDigitOrbits:W,curves},null,2));
console.log("Exact Tate norm, digit, and integral elliptic certificates passed.");
