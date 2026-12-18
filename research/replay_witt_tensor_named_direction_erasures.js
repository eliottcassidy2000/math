"use strict";
function check(x){if(!x)throw Error("support certificate");}
function gcd(a,b){return b===0n?a:gcd(b,a%b);}
function tuples(k,r){let S=[[]];for(let j=0;j<k;j++)S=S.flatMap(s=>Array.from({length:r},(_,i)=>s.concat(i)));return S;}
function erased(k,n,f,visit){const z=[];function dfs(lo){visit(z);if(z.length===f)return;for(let j=lo;j<k*n;j++){z.push(j);dfs(j+1);z.pop();}}dfs(0);}
function top(E,a,k,f){let yes=true;erased(k,a.length,f,S=>{
 const r=E.filter(e=>e.every((i,s)=>!S.includes(s*a.length+i)));
 const g=r.reduce((d,e)=>gcd(d,e.reduce((x,i)=>x*a[i],1n)),0n);if(g!==1n)yes=false;
});return yes;}
for(let k=2;k<=4;k++)for(let n=2;n<=5;n++){
 const a=[2n,3n,5n,7n,11n].slice(0,n);
 for(let f=0;f<=n-2;f++){
  const E=Array.from({length:f+2},(_,i)=>Array(k).fill(i));check(top(E,a,k,f));check(!top(E.slice(1),a,k,f));
 }
}
const T=[[0,0,0],[0,1,1],[1,0,1],[1,1,0]];
check(top(T,[1n,1n],3,1)&&!top(T,[1n,1n],3,2));
check(T.every((a,i)=>T.slice(i+1).every(b=>a.some((x,j)=>x===b[j]))));
{
 const E=[[0,0],[1,1],[2,2]],a=[2n,3n,5n];check(top(E,a,2,1)&&top(tuples(2,3),a,2,1));
}
