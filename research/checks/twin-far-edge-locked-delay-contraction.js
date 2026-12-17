// Integer transcript of the repeated beta-delay versus one alpha-delay.
const abs=x=>x<0n?-x:x;
let checks=0;
for(let k=2;k<=9;k++){
 const Q=4n**BigInt(k), min=1n;
 for(let j=0;j<3**k;j++){
   let t=j,prod=1n; const coeff=Array(2*k).fill(0n);
   for(let i=0;i<k;i++){
     const w=BigInt(1+t%3);t=(t-t%3)/3;
     coeff[k+i]-=prod*(4n-w)*4n**BigInt(k-i-1);
     prod*=w;
   }
   coeff[k]+=prod;
   const norm=coeff.reduce((s,z)=>s+abs(z),0n);
   if(norm>Q-2n*min**BigInt(k))throw Error("lost the shared signed endpoint");
   checks++;
 }
}
console.log(checks+" exact signed unrolling checks");
