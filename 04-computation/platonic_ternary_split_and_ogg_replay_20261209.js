'use strict';
function ok(x){if(!x)throw Error("certificate failure");}
const mod=(v,q)=>(v%q+q)%q;
function perm(a){return !a.length?[[]]:a.flatMap((x,i)=>perm(a.filter((_,j)=>i!==j)).map(p=>[x,...p]));}
const ports=[];
for(let r=0;r<4;r++){
 const E=(i,j)=>i===3?j<r:j===3?i>=r:(j-i+3)%3===1;
 const p=perm([0,1,2,3]).filter(a=>a.every((x,i)=>!i||E(a[i-1],x)));
 ports.push([p.length,p.filter(a=>a[0]===3).length,p.filter(a=>a[3]===3).length]);
}
ok(JSON.stringify(ports)===JSON.stringify([[3,0,3],[5,1,2],[5,2,1],[3,3,0]]));
const T=n=>n*(n+1)*(n+2)/6;
const F=[T,n=>n**3,n=>(2*n**3+n)/3,n=>(5*n**3-5*n**2+2*n)/2,n=>(9*n**3-9*n**2+2*n)/2];
const coeff=[[1,0,0],[1,4,1],[1,2,1],[1,8,6],[1,16,10]];
for(let n=1;n<=80;n++)for(let i=0;i<F.length;i++)ok(F[i](n)===coeff[i].reduce((s,a,j)=>s+a*T(n-j),0));
const sum=(A,B,q)=>new Set([...A].flatMap(a=>[...B].map(b=>(a+b)%q)));
let congruences=0, mixed=0;
for(const [p,q] of [[2,32],[3,81],[5,25],[7,49],[11,121],[13,169],[17,17],[19,19],[23,23],[31,31]]){
 const images=F.map(f=>new Set(Array.from({length:6*q},(_,n)=>mod(f(n),q))));
 let cap=p===2?[1,2,1,1,1]:p===3?[1,4,1,2,1]:[2,p===7?3:(q===p&&p%3===2?1:2),2,p===5?1:2,2];
 for(let i=0;i<5;i++){
  let R=new Set([0]);for(let j=1;j<=cap[i];j++){R=sum(R,images[i],q);ok((R.size===q)===(j===cap[i]));}
  congruences++;
 }
 for(let i=0;i<5;i++)for(let j=i;j<5;j++)if(i!==1||j!==1){
  ok(sum(images[i],images[j],q).size===q);mixed++;
 }
}
const Ogg=[2,3,5,7,11,13,17,19,23,29,31,41,47,59,71];
const prime=n=>n>1&&Array.from({length:Math.max(0,Math.floor(Math.sqrt(n))-1)},(_,i)=>i+2).every(d=>n%d);
const primes=Array.from({length:101},(_,i)=>i+1).filter(prime);
function ss(p){
 if(p<5)return {p,total:1,rational:1,pairs:0};
 const square=new Set(Array.from({length:p-1},(_,i)=>(i+1)**2%p));
 const d=Array.from({length:p-1},(_,i)=>i+1).find(x=>!square.has(x));
 const a=x=>x%p,b=x=>Math.floor(x/p);
 const elt=(u,v)=>mod(u,p)+p*mod(v,p);
 const add=(x,y)=>elt(a(x)+a(y),b(x)+b(y));
 const neg=x=>elt(-a(x),-b(x));
 const sub=(x,y)=>add(x,neg(y));
 const m=(x,y)=>elt(a(x)*a(y)+d*b(x)*b(y),a(x)*b(y)+a(y)*b(x));
 function P(x,n){let r=1;while(n){if(n&1)r=m(r,x); n>>=1;x=m(x,x);}return r;}
 const inv=x=>P(x,p*p-2);
 let choose=1;const c=[],h=(p-1)/2;
 for(let i=0;i<=h;i++){c.push(choose**2%p);choose=m(m(choose,h-i),inv(i+1));}
 const I=new Set();let roots=0;
 for(let x=2;x<p*p;x++){
  let y=0;for(let i=h;i>=0;i--)y=add(m(y,x),c[i]);if(y)continue;
  roots++;
  const j=m(m(256%p,P(add(sub(1,x),m(x,x)),3)),inv(m(m(x,x),P(sub(1,x),2))));
  I.add(j);
 }
 ok(roots===h&&[...I].every(x=>I.has(P(x,p))));
 const f=[...I].filter(x=>b(x)===0).length;
 return {p,total:I.size,rational:f,pairs:(I.size-f)/2};
}
const result=primes.map(ss);
ok(JSON.stringify(result.filter(x=>x.pairs===0).map(x=>x.p))===JSON.stringify(Ogg));
if(typeof console!=="undefined")console.log(JSON.stringify({ports,congruences,mixed,modular:result},null,2));
