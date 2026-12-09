"use strict";
const ck=(b,m)=>{if(!b)throw Error(m);};
const eq=(a,b,m)=>ck(JSON.stringify(a)===JSON.stringify(b),m+": "+JSON.stringify([a,b]));
const mod=(a,m)=>(a%m+m)%m,F=x=>(x*x-x-6)/2;
function word(x,n){
 let s="";
 for(let i=n;i>0;i--){s+=mod(x,2);x=mod(F(x),2**(i-1));}
 return s;
}
const v2=x=>{x=Math.abs(x);let n=0;while(x%2===0){x/=2;n++;}return n;};
function greedy(xs){
 let taken=[],d=[];
 while(xs.length){
  const cost=x=>taken.reduce((s,y)=>s+v2(x-y),0);
  xs.sort((x,y)=>cost(x)-cost(y)||x-y);
  let x=xs.shift();d.push(cost(x));taken.push(x);
 }
 return [taken,d];
}
for(let n=1;n<=9;n++){
 const xs=Array.from({length:2**n},(_,i)=>i);
 eq(new Set(xs.map(x=>word(x,n))).size,2**n,"parity chart bijection");
 if(n<=7)eq(greedy(xs.slice())[1],xs.map(k=>{let e=0;while(k){k=Math.floor(k/2);e+=k;}return e;}),"full-period Smith exponents");
 for(const x of xs)if(n>=2){const y=x+2**n;eq(v2(F(F(y))-F(F(x))),n-2,"two-step exact 4-adic expansion");}
}
const six=[0,3,4,5,6,7], rr=greedy(six.slice());
eq(rr,[[0,3,5,6,4,7],[0,0,1,1,3,3]],"primitive period 3 Smith form");
eq(rr[0].map(x=>six.filter(y=>y!==x).reduce((t,y)=>t+v2(x-y),0)),[3,3,2,2,3,3],"labeled conductor depths");
const V=[0,1,2,3], ws=six.map(x=>word(x,3));
function edge(w){
 let [a,b,c]=[...w].map(Number), d=2*(a^b)+(b^c);
 return (a+b+c===1?[0,d]:V.filter(y=>y!==0&&y!==d)).join("");
}
const M=x=>((x%2)*2)+(Math.floor(x/2)^(x%2));
const cycle=w=>w.slice(1)+w[0], comp=w=>[...w].map(x=>1-Number(x)).join("");
eq(new Set(ws.map(edge)).size,6,"all K4 edges exactly once");
for(const w of ws){
 eq(edge(cycle(w)),[...edge(w)].map(Number).map(M).sort().join(""),"rooted K4 equivariance");
 eq(edge(comp(w)),V.filter(x=>!edge(w).includes(String(x))).join(""),"opposite edge involution");
}
const de=ws.map(w=>[w.slice(0,2),w.slice(1)].sort().join("-"));
eq(new Set(de).size,5,"de Bruijn is not the simple K4");
const fair=Array.from({length:4},()=>[0,0,0]);
for(const w of ws){
 const wt=[...w].reduce((s,x)=>s+Number(x),0);
 const orbit=[w,cycle(w),cycle(cycle(w))].sort();
 fair[wt][orbit.indexOf(w)]++;
}
eq(fair,[[0,0,0],[1,1,1],[1,1,1],[0,0,0]],"one fair pair and one deferred word in each level-three weight shell");
const labels=[0,1,2];
const E=(i,j)=>labels.map(a=>labels.map(b=>Number(a===i&&b===j)));
const star=(A,B)=>labels.map(i=>labels.map(j=>Number(labels.some(k=>A[i][k]&&B[k][j]))));
for(const i of labels){
 const j=(i+1)%3;
 for(let bits=0;bits<8;bits++){
   const D=labels.map(a=>labels.map(b=>a===b?((bits>>a)&1):0));
   eq(star(star(E(j,i),D),E(i,j))[j][j],(bits>>i)&1,"Boolean seam bit");
   eq(star(D,E(i,j))[i][j],(bits>>i)&1,"Boolean seam bit visible off diagonal");
 }
}
console.log("PASS: exact two-step cylinders at powers of four, Newton Smith slots, K4 and de Bruijn maps, and Boolean seam lower bound.");
