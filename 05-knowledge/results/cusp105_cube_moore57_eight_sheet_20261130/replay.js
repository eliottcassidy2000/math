'use strict';
const A=require('node:assert/strict');
const R=n=>Array.from({length:n},(_,i)=>i),pop=n=>n.toString(2).replaceAll('0','').length;
const ps=[3,5,7],tag=(n)=>ps.reduce((m,p,i)=>{let v=0;while(!(n%p)){n/=p;v^=1;}return m|(v<<i)},0);
const d=j=>ps.reduce((p,x,i)=>j>>i&1?p*x:p,1);
for(let j=0;j<8;j++)for(let k=1;k<=20;k++){
 A.equal(tag(d(j)*k*k),j);A.equal(tag(5*d(j)*k*k),j^2);}
let words=[];
function run(w){if(w.length===8){if(w.at(-1)===4)words.push(w);return;}
 for(let k=0;k<3;k++){let x=w.at(-1)^(1<<k);if(!w.includes(x))run([...w,x]);}}
run([0]);
A.equal(words.length,4);
A.deepEqual(words.filter(w=>w[1]===2&&w.at(-2)===6).map(w=>w.map(d)),[[1,5,15,3,21,105,35,7]]);
console.log('Four Gray words, unique pair of 5-interfaces; all valuation addresses verified.');
function cusp(primes){
 let N=primes.reduce((a,b)=>a*b),m=1<<primes.length;
 const index=primes.reduce((a,b)=>a*(1+b),1);
 const e2=R(N).filter(x=>(x*x+1)%N===0).length,e3=R(N).filter(x=>(x*x+x+1)%N===0).length;
 const genus=1+index/12-e2/4-e3/3-m/2;return [genus,index,e2,e3,m];}
let g57=cusp([3,19]),g105=cusp([3,5,7]);A(Math.abs(g57[0]-5)<1e-9);
A.deepEqual(g57.slice(1),[80,0,2,4]);A.deepEqual(g105,[13,192,0,0,8]);
const H=(x,y)=>(pop(x&y)&1)?-1:1;
for(let primes of [[3,19],[3,5,7]]){
 let n=1<<primes.length;
 for(let z=0;z<n;z++){
  let eig=primes.reduce((a,p,i)=>a*(p+H(z,1<<i)),1);
  for(let x of R(n)){
   let v=R(n).reduce((a,y)=>a+H(y,z)*primes.reduce((k,p,i)=>((x^y)>>i&1)?k:k*p,1),0);
   A.equal(v,eig*H(x,z));}
 }
}
for(let q of [2,4,8])A.equal((8*57*56/q)%15,({2:3,4:9,8:12})[q]);
let N=0;
function hist(a,l){if(a.length===7){
 let r=[...a,l],plus=[],minus=[];
 for(let i=0;i<8;i++)if(!r[i])minus.push(i);else for(let j=1;j<r[i];j++)plus.push(i);
 A.equal(plus.length,minus.length);
 let e=plus.map((v,i)=>v^minus[i]);
 let q=r.reduce((s,h)=>s+h*(h-1)/2,0);A(q>=e.length);
 for(let chi=1;chi<8;chi++)if(e.every(v=>H(chi,v)===1))
  A.equal(r.reduce((s,h,j)=>s+h*H(chi,j),0),0);
 N++;return;}
 for(let v=0;v<=l;v++)hist([...a,v],l-v);}
hist([],8);
for(let a=1;a<8;a++)for(let b=1;b<8;b++)A(R(8).some(chi=>chi&&H(chi,a)===1&&H(chi,b)===1));
console.log(N+' exact-load displacement histograms; two differences cannot reach all seven signed blocks.');
