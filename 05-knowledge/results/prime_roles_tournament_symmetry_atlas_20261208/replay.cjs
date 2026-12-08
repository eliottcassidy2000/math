
"use strict";
const eq=(a,b)=>{if(JSON.stringify(a)!==JSON.stringify(b))throw Error(JSON.stringify([a,b]));};
function counts(A){
 const n=A.length,F=(1<<n)-1,W=new Float64Array((F+1)*n),C=new Float64Array(F+1);C[0]=1;
 for(let i=0;i<n;i++)W[(1<<i)*n+i]=1;
 for(let S=1;S<=F;S++)for(let x=S;x;x&=x-1){
  const i=31-Math.clz32(x&-x),v=W[S*n+i];C[S]+=v;
  if(v)for(let y=A[i]&~S;y;y&=y-1){let z=y&-y;W[(S|z)*n+31-Math.clz32(z)]+=v;}
 }
 return [C[F],C.reduce((a,v,S)=>a+v*C[F^S],0)];
}
function reflect(p,D){
 const h=(p-1)/2,F=(1<<h)-1;let C=0;
 function dfs(S,v){if(S===F){if(D.includes((p-v)%p))C++;return;}
 for(let x=1;x<p;x++){const j=Math.min(x,p-x)-1;if(!(S>>j&1)&&(!S||D.includes((x-v+p)%p)))dfs(S|1<<j,x);}}
 dfs(0,0);return C;
}
for(const p of [3,5,7,11,13]){
 const h=(p-1)/2,A=[];
 for(let k=0;k<1<<h;k++){
  const D=Array.from({length:h},(_,i)=>k>>i&1?p-i-1:i+1);
  const d=Array.from({length:p-1},(_,i)=>i+1).filter(u=>D.every(v=>D.includes(u*v%p))).length;
  const row=Array.from({length:p},(_,x)=>D.reduce((r,y)=>r|1<<((x+y)%p),0));
  const [H,Q]=counts(row),f=reflect(p,D);
  eq(H%(p*d),0);eq(f%d,0);eq((H/(p*d)-f/d)%2,0);
  A.push([H,Q,d,f]);
 }
 let min=Math.min(...A.map(x=>x[0])),shell=Math.min(...A.map(x=>x[0]+x[1]));
 console.log(JSON.stringify({p,min,shell,packets:[...new Set(A.map(x=>JSON.stringify(x)))].map(JSON.parse)}));
}

function u(n){while(n%2===0)n/=2;return n;}
function div(n){return Array.from({length:n},(_,i)=>i+1).filter(i=>n%i===0);}
function mu(n){let r=1;for(let i=2;i<=n;i++)if(n%i===0){n/=i;if(n%i===0)return 0;r=-r;}return r;}
function classes(p,d){const n=div(u(p-1)/d).reduce((s,e)=>s+BigInt(mu(e))*(1n<<BigInt((p-1)/(2*d*e))),0n), orbit=BigInt((p-1)/d);eq(String(n%orbit),"0");return String(n/orbit);}
eq([classes(7,1),classes(7,3),classes(17,1),classes(23,1),classes(23,11),classes(89,11)],["1","1","16","93","1","2"]);
console.log("PASS: explicit prime circulant packets, second-shell minima inputs, converse words and divisor-inversion counts");
