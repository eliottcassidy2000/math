const falling=(a,j)=>{let f=1n;for(let i=0;i<j;i++)f*=BigInt(a-i);return f;};
function test(q,K){
 const M=q**3,N=M**K,L=M-q+1,d=L**K-1;
 const compatible=(a,b)=>{for(let i=0;i<K;i++){
  let x=a%M,y=b%M;if(x!==y&&Math.floor(x/q)===Math.floor(y/q))return false;
  a=Math.floor(a/M);b=Math.floor(b/M);
 }return true;};
 let direct=[0n,0n,0n],packed=[0n,0n,0n],allowed=0;
 for(let y=1;y<N;y++)if(!compatible(0,y)){
   allowed++;let c=0;
   for(let z=0;z<N;z++)c+=+(compatible(0,z)&&compatible(y,z));
   for(let j=1;j<=3;j++)direct[j-1]+=falling(2*d-c,j);
 }
 let s=0;
 for(let i=0;i<=K;i++)for(let j=1;i+j<=K;j++){
   let k=K-i-j;const w=Number(falling(K,i)/falling(i,i)*falling(K-i,j)/falling(j,j))*(q-1)**j*(M-q)**k;
   const c=L**i*(M-q)**j*(M-2*q+2)**k;s+=w;
   for(let h=1;h<=3;h++)packed[h-1]+=BigInt(w)*falling(2*d-c,h);
 }
 if(s!==allowed||allowed!==N-L**K||String(direct)!==String(packed))throw Error([q,K,direct,packed]);
 return {q,K,N,allowed};
}
console.log([[3,1],[3,2],[9,1]].map(([q,K])=>test(q,K)));
