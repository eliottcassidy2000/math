"use strict";
const assert=(b,s)=>{if(!b)throw Error(s)};
const gcd=(a,b)=>b?gcd(b,a%b):a;
const div=n=>Array.from({length:n},(_,i)=>i+1).filter(d=>n%d===0);
const phi=n=>Array.from({length:n},(_,i)=>i+1).filter(i=>gcd(n,i)===1).length;
const prime=n=>n>1&&div(n).length===2;
function genera(N){
 const D=div(N),mu=D.filter(prime).reduce((h,p)=>h*(p*p-1)/(p*p),N*N/2);
 const c=D.reduce((a,e)=>a+phi(e)*phi(N/e),0)/2;
 const o=D.filter(e=>(N/e)%2===1).reduce((a,e)=>a+phi(e)*phi(N/e),0)/2;
 return [N,1+mu/12-c/2,N%2===0?1+mu/6-c+o/2:null];
}
const rows=Array.from({length:200},(_,i)=>genera(i+5));
assert(rows.filter(r=>r[1]===0).map(r=>r[0]).join()==="5,6,7,8,9,10,12","cyclic genus");
assert(rows.filter(r=>r[2]===0).map(r=>r[0]).join()==="6,8","noncyclic genus");
const mod=(a,p)=>(a%p+p)%p;
function fixedCubic(p,c){
 const Q=new Set(Array.from({length:p-1},(_,i)=>(i+1)**2%p));
 const chi=x=>mod(x,p)===0?0:Q.has(mod(x,p))?1:-1;
 let obs=[0,0,0],fib=new Int8Array(p);
 for(let x=0;x<p;x++)fib[mod(x*x*x+c*x,p)]++;
 for(let u=1;u<p;u++){if(fib[u]===0)obs[0]++;if(fib[u]===1)obs[1]++;if(fib[u]===3)obs[2]++;}
 const t=chi(-3),r=1+chi(-3*c),q=chi(-c);
 const theory=[(p-t)/3,(p+t-r)/2-(q===-1?1:0),(p-t-3*r)/6-(q===1?1:0)];
 assert(obs.join()===theory.join(),"Pollock 2-torsion");
 return obs;
}
for(let p=5;p<96;p++)if(prime(p))for(let c=1;c<p;c++)fixedCubic(p,c);
function pts(p,D){
 let n=1;for(let x=0;x<p;x++)for(let y=0;y<p;y++)if(mod(y*y-x*x*x-D,p)===0)n++;
 return n;
}
assert(pts(5,-27)%3===0&&pts(7,-27)%3===0
  &&[0,1,2,3,4,5,6].every(x=>x*x*x%7!==108%7),"3-isogenous local/global");
const F=4294967297n,x=65536n,C=20449n,D=62264n;
assert(gcd(F,x*D-C)===641n&&gcd(F,x*D+C)===6700417n,"Fermat determinants");
console.log({boundaryGenus:rows.slice(0,12),octahedralAt5:fixedCubic(5,2),isogenyCounts:[pts(5,-27),pts(7,-27)]});
