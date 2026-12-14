const fac=k=>{let f=1n;for(let i=2;i<=k;i++)f*=BigInt(i);return f;};
function det(M){
 if(!M.length)return 1n;
 return M[0].reduce((S,a,i)=>S+(i%2?-1n:1n)*a*det(M.slice(1).map(r=>r.filter((_,j)=>j!==i))),0n);
}
function verify(n,L){
 const map=new Map(), C=Array(n*n).fill(0);
 function walk(a,u,k){
  if(!k){
   const key=[a,u,...C].join(',');map.set(key,(map.get(key)||0)+1);return;
  }
  for(let v=0;v<n;v++){C[u*n+v]++;walk(a,v,k-1);C[u*n+v]--;}
 }
 for(let a=0;a<n;a++)walk(a,a,L);
 for(const [key,ways] of map){
  const [a,b,...c]=key.split(',').map(Number),out=Array.from({length:n},(_,i)=>c.slice(i*n,(i+1)*n).reduce((a,b)=>a+b,0));
  const V=out.flatMap((z,i)=>z||i===b?[i]:[]),T=V.filter(i=>i!==b);
  const lap=T.map(i=>T.map(j=>BigInt((i===j?out[i]:0)-c[i*n+j])));
  const num=det(lap)*V.reduce((v,i)=>v*fac(out[i]-1+(i===b)),1n);
  const den=c.reduce((d,k)=>d*fac(k),1n);
  if(num!==den*BigInt(ways))throw Error([n,L,a,b,c,ways,num,den]);
 }
 return map.size;
}
let cases=0;for(let n=1;n<=3;n++)for(let L=1;L<=8;L++)cases+=verify(n,L);
console.log(cases);
