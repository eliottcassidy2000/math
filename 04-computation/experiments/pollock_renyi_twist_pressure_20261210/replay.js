const eq=(a,b)=>{if(a!==b)throw Error(String(a)+" != "+String(b));};
function paths(k,h,e){
 let T=1n;
 for(let a=0;a<2;a++){
  let V=[0n,1n].map((_,s)=>a>=1&&a<=k&&s===1?h:1n);
  for(let i=a+2;i<=k+1;i+=2){
   const W=[0n,0n];
   for(let s=0;s<2;s++)for(let t=0;t<2;t++){
    const M=(i<=k&&t===1?1:0)+(Number(s===t)===e?1:0);
    W[t]+=V[s]*h**BigInt(M);
   }
   V=W;
  }
  T*=V[0]+V[1];
 }
 return T;
}
function brute(k,h,e){
 let T=0n,low=Infinity;
 for(let x=0;x<1<<(k+2);x++){
  let M=0;
  for(let i=1;i<=k;i++)M+=(x>>i&1)+Number(Number((x>>(i-1)&1)===(x>>(i+1)&1))===e);
  T+=h**BigInt(M);low=Math.min(low,M);
 }
 return [T,low];
}
let tests=0;
for(const e of [0,1])for(let k=1;k<=13;k++)for(const h of [1n,2n,3n,5n]){
 const [v,m]=brute(k,h,e);
 eq(paths(k,h,e),v);eq(m,e?Math.floor(k/4)+Math.floor((k+1)/4):0);tests++;
}
function lam(h,e){
 return e?(h*h+h+Math.sqrt((h*h-h)**2+4*h))/2:(h+1+Math.sqrt((h-1)**2+4*h*h))/2;
}
function R(q,e){
 const h=(1/3)**q+(2/3)**q;
 return (Math.log2(lam(h,e))-q)/(1-q);
}
console.log({tests,topological:[R(0,1),R(0,0)],collision:[R(2,1),R(2,0)]});