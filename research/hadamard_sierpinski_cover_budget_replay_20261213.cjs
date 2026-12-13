const gcd=(a,b)=>{while(b){const c=a%b;a=b;b=c;}return a<0n?-a:a};
const pow=(a,e,m)=>{let z=1n;while(e){if(e&1n)z=z*a%m;e>>=1n;if(e)a=a*a%m;}return z};
function weightedCoverCheck(B,caseList) {
  const prime=new Uint8Array(B+2);prime.fill(1,2);
  for(let d=2;d*d<=B+1;d++) if(prime[d])
    for(let j=d*d;j<=B+1;j+=d) prime[j]=0;
  return caseList.map(([k,n])=>{
    const t=(BigInt(k)<<BigInt(n))+1n;
    let a=2n;
    for(let p=2;p<=B+1;p++) if(prime[p])
      for(let j=0;j<Math.floor(B/(p-1));j++) a=pow(a,BigInt(p),t);
    return [k,n,gcd(a-1n,t).toString()];
  });
}
const cases=[[21181,620],[22699,190],[24737,991],[55459,130],[67607,531]];
const results=weightedCoverCheck(1000000,cases);
console.log(results);
if(results.some(x=>x[2]!=="1")) throw new Error("weighted cover bound failed");
const n27=(78557n<<27n)+1n;
for(const d of [10n,18n,24n,32n]) if(gcd(n27,(1n<<d)-1n)!==1n) throw new Error("control failed");
const covering=[[3,2,0],[5,4,1],[7,3,1],[13,12,11],[19,18,15],[37,36,27],[73,9,3]];
for(let n=1;n<=36;n++) if(!covering.some(([q,d,r])=> n%d===r&&(q<2*78557+1)&&
  pow(2n,BigInt(d),BigInt(q))===1n&&(78557n*pow(2n,BigInt(n),BigInt(q))+1n)%BigInt(q)===0n))
  throw new Error("not covered");
if(process.argv.includes("--all-k")) {
  let L=1n;
  for(let j=1n;j<=256n;j++)L=L/gcd(L,j)*j;
  let last=[0,0];
  for(let k=1;k<78557;k+=2){
    let x=2n*BigInt(k)+1n, n=1;
    while(n<=433&&gcd(x,pow(2n,L,x)-1n)!==1n){x=(x<<1n)-1n;n++}
    if(n>433) throw new Error("unresolved multiplier "+k);
    if(n>last[1]) last=[k,n];
  }
  console.log("latest escape",last);
}
