const M=[50000,48039,45981,43791,41476,39045,36540,33936,31239,28460,25615,22717,19780,16819,13848,10887,7989,5121,2293,0,0,0,0,0,0,0,0,0,0,0,0,0,0].map(BigInt);
const N=BigInt(M.length-1),P=100000n,Z=10n**14n;
const ceiling=(n,d)=>(n+d-1n)/d;
const W=i=>i===0||i===M.length-1?1n:2n;
let save=0n,pen=0n,env=0n,dual=0n,linear=0n;
for(let i=0;i<M.length;i++){
 let lo=0n,hi=0n;
 for(let j=0;j<M.length;j++){
  let s=M[i]+M[j],a=P-s;
  if(2n*s>=P)continue;
  let den=4n*a*a, gn=den-P*P, fn=P*(2n*a-P);
  lo+=W(j)*(Z*gn/den);hi+=W(j)*ceiling(Z*gn,den);
  save+=W(i)*W(j)*(Z*fn/den);
  dual+=W(i)*W(j)*ceiling(Z*(P*fn-s*gn),P*den);
 }
 if(hi>2n*BigInt(i)*Z)throw ["infeasible",i];
 let du=ceiling(2n*BigInt(i)*Z-lo,2n*N),dl=(2n*BigInt(i)*Z-hi)/(2n*N);
 if(du>env)env=du;
 pen+=W(i)*(env-dl);
 if(i<M.length-1){let I=BigInt(i),delta=M[i+1]-M[i];linear+=6n*I*M[i]+3n*(I*delta+M[i])+2n*delta}
}
const upper=Z/2n-save/(4n*N*N)+ceiling(pen,2n*N);
const lower=Z/2n-ceiling(dual,4n*N*N)-ceiling(Z*linear,3n*N*N*P);
if(upper>344334n*Z/1000000n || lower<344100n*Z/1000000n)throw [upper.toString(),lower.toString()];
console.log(Number(lower)/Number(Z),Number(upper)/Number(Z));