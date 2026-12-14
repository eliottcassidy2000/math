"use strict";
function r(q){
 const L=q-1, n=BigInt(L), F=(1n<<n)-1n;
 function rot(m,s){let k=BigInt(s);return ((m<<k)|(m>>(n-k)))&F;}
 let cases=0,fail=0,proper=0,eq=0;const v=[];
 function visit(lo,M){
  cases++;
  if(M&(1n<<(n/2n)))return;
  fail++;
  const H=[];for(let x=0;x<L;x++)if(rot(M,x)===M)H.push(x);
  const d=L/H.length,k=v.filter(a=>!H.includes(a)).length;
  if(H.some(x=>x%2)||k>d/2-1||d!==2&&d<6)throw Error(JSON.stringify({q,v,H}));
  if(d>2)proper++;
  if(k===d/2-1)eq++;
  if(v.length===5)return;
  for(let x=lo;x<=L/2;x++){v.push(x);visit(x,M|rot(M,x)|rot(M,L-x));v.pop();}
 }
 visit(1,1n);return {q,cases,fail,proper,eq};
}
const ans=[7,11,19,23,31,47].map(r);
const f=u=>u?1-u+u*Math.log(u):1;
let a=0,b=1;for(let i=0;i<55;i++){const m=(a+b)/2;if(f(m)>.5)a=m;else b=m;}
const root=(a+b)/2,c1=5/16-Math.LN2/8+(root*root-root)/4,c2=(1-root+root*root)/4;
if(!(c1>.18789&&c1<.18791&&c2>.21203&&c2<.21206))throw Error("constants");
console.log({ans,root,c1,c2});
