"use strict";
const A=require("node:assert/strict");
const mod=(n,p)=>(n%p+p)%p;
const primes=[];
for(let p=2;p<5000;p++)if(!primes.some(q=>q*q<=p&&p%q===0))primes.push(p);
function eps(p){return p%5===1||p%5===4?1:-1;}
function fib(n,p){if(!n)return [0,1];const [a,b]=fib(n>>1,p),x=mod(a*(2*b-a),p),y=mod(a*a+b*b,p);return n&1?[y,(x+y)%p]:[x,y];}
function d7(x,p){const y=x*x%p;return mod(x*mod(y*mod(y*(y-7)+14,p)-7,p),p);}
const counts={identity:0,translation:0,m2:0,m3:0,m6:0};
const first={};const early={};let transported=0;
for(const p of primes)if(p!==5&&p!==7){
 const a=mod(eps(p)*p,7);
 let b=1,k=0;do{b=b*a%7;k++;}while(b!==1);
 const type=k===1?(fib((p-eps(p))/7,p)[0]===0?"identity":"translation"):"m"+k;
 const R3=[],R7=[];for(let x=0;x<p;x++){const v=d7(x,p);if(v===3%p)R3.push(x);if(v===7%p)R7.push(x);}
 A.equal(R3.length,type==="identity"?7:type==="translation"?0:1);
 if(p!==3)A.deepEqual(R3.map(x=>mod(x*x-2,p)).sort((a,b)=>a-b),R7),transported++;
 counts[type]++;first[type]??=p;
 if(type==="identity")early[eps(p)]??=p;
}
function matching(L){
 if(!L.length)return [[]];
 const x=L[0];return L.slice(1).flatMap((y,k)=>matching(L.filter((_,j)=>j!==0&&j!==k+1)).map(z=>[[x,y],...z]));
}
const canon=(c,M)=>c+":"+M.map(E=>E.toSorted((x,y)=>x-y).join("")).sort().join(",");
const charts=new Map;
for(let c=0;c<7;c++)for(const M of matching([0,1,2,3,4,5,6].filter(i=>i!==c)))charts.set(canon(c,M),[c,M]);
A.equal(charts.size,105);
const shapes=[], seen=new Set, affineCounts=[];
for(const [q,[c,M]] of charts){if(seen.has(q))continue;let orbit=new Set();
 for(let a=1;a<7;a++)for(let b=0;b<7;b++){const t=x=>(a*x+b)%7;orbit.add(canon(t(c),M.map(E=>E.map(t))));}
 shapes.push(orbit.size);orbit.forEach(x=>seen.add(x));
}
A.deepEqual(shapes.sort((a,b)=>a-b),[7,14,21,21,42]);
for(let a=1;a<7;a++)for(let b=0;b<7;b++){
 const h=x=>(a*x+b)%7;
 const fixed=[0,1,2,3,4,5,6].filter(x=>h(x)===x).length;
 const Q=[1,2,4];const phases=new Set(Q.map(x=>(a*x)%7)).has(1)?0:1;
 A.equal(Q.every(x=>Q.includes((a*x)%7)),phases===0);
 let n=0;
 for(let c=0;c<7;c++){
  const M=[1,2,3].map(d=>[mod(c+d,7),mod(c-d,7)]);
  if(canon(c,M)===canon(h(c),M.map(E=>E.map(h))))n++;
 }
 A.equal(n,fixed);
}
function O(x){return (2*x*x*x+x)/3;}
for(let s=1;s<=30;s++)for(let t=0;t<s;t++)A.equal(O(s+t)+O(s-t),2*O(s)+4*s*t*t);
// Exact order-seven point for the chosen Tate normal form.
function f(x,y){return y*y-x*y-4*y-x*x*x+4*x*x;}
for(const [x,y] of [[0,0],[4,8],[2,2],[2,4],[4,0],[0,4]])A.equal(f(x,y),0);
A.equal([9,10,39,21,28,24,25].reduce((s,x)=>s+O(x),0),81192);
A.equal((225*64)-512-6912-8640,-1664);
console.log({counts,first,firstSplitByEpsilon:early,transported,chartOrbits:shapes});
