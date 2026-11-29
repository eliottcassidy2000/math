"use strict";
function checkWieferich(N){
  const c=new Uint8Array(N+1);
  for(let p=2;p*p<=N;p++)if(!c[p])for(let k=p*p;k<=N;k+=p)c[k]=1;
  const out=[];
  for(let p=3;p<=N;p+=2)if(!c[p]){
    let r=1n,b=2n,k=p-1,m=BigInt(p)**2n;
    while(k){if(k%2)r=r*b%m;b=b*b%m;k>>=1;}
    if(r===1n){
      let d=1,x=2%p;
      while(x!==1){x=2*x%p;d++}
      out.push([p,d]);
    }
  }
  if(JSON.stringify(out)!=="[[1093,364],[3511,1755]]")throw Error("Wieferich check");
  return out;
}
function certify(P,d,hNum,hDen,power10){
  if(2n**(d-1n)>P)throw Error("invalid order bound");
  let j=0n, num=1n, den=1n;
  while(d*hNum-hDen*j>0n){
    num*=d*hDen;
    den*=P*(d*hNum-hDen*j);
    j++;
  }
  if(num*10n**BigInt(power10)>=den)throw Error("decimal bound");
  return {cutoff:String(P),minOrder:String(d),moment:String(j),power10};
}
console.log(checkWieferich(1000000));
console.log(certify(1000000n,20n,78n,125n,70));
console.log(certify(4000000000000n,42n,78n,125n,322));
console.log(certify(1000000n,20n,307n,500n,69));
console.log(certify(4000000000000n,42n,307n,500n,310));
