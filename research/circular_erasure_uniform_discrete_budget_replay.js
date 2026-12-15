// Exact pure-erasure recurrence and the uniform discrete coefficient.
const get=(r,D,k)=>{
 if(r===0||D<=0)return 0;
 if(k===1)return r*D;
 const key=[r,D,k].join();
 if(memo.has(key))return memo.get(key);
 let best=get(r,D,k-1);
 for(let t=1;t<best;t++){
  let tail=get(r,D-t,k-1);
  for(let l=1;l<r&&t*l<r*D;l+=2)
    tail=Math.max(tail,get((l+1)/2,D-Math.floor(t*l/r),k-1));
  best=Math.min(best,t+tail);
 }
 memo.set(key,best);return best;
};
const memo=new Map();
const leading=(r,D,k)=>{
 const S=D+k-1,a=Math.floor(S/k),b=S%k;
 return k*(r*a**(k-b)*(a+1)**b/2**(k-1))**(1/k);
};
let n=0,m=0;
for(let r=1;r<=90;r++)for(let D=1;D<=12;D++)for(let k=2;k<=5;k++){
 const f=get(r,D,k),x=leading(r,D,k);
 m=Math.max(m,Math.abs(f-x)/D); n++;
 // For each integer opening t>=D and residual d, verify exact signed rounding.
 for(let t=D;t<=Math.min(r*D, 2*D+12);t++)for(let d=1;d<=D;d++){
  const M=D-d+1;
  const q=Math.floor((Math.ceil(r*M/t)-1+1)/2);
  // q = floor(ceil(X)/2): count the positive odd integers strictly below X.
  let actual=0;
  for(let l=1;l<r&&t*l<r*M;l+=2)actual++;
  if(actual!==q||Math.abs(2*q-r*M/t)>1+1e-10)throw Error([r,D,t,d,q,actual]);
 }
}
console.log({n,m, sample:[2,3,4,5,6].map(D=>[D,get(90,D,3),leading(90,D,3)])});