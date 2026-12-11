const A=require('node:assert/strict');
const gcd=(a,b)=>b===0n?a:gcd(b,a%b);
const prime=n=>n>=2&&!Array.from({length:Math.max(0,Math.floor(Math.sqrt(n))-1)},(_,i)=>i+2).some(d=>n%d===0);
let checks=0;
for(let M=8;M<=1024;M*=2){
  const V=[];let C=1n;
  for(let k=1;k<M;k++){C=C*BigInt(M-k+1)/BigInt(k);if(k%4===0)V.push([k,C]);}
  let predicted=2n;
  for(let p=3;p<=M;p+=2)if(prime(p)){
    const L=[[],[]];
    let n=M,t=1;
    while(n){for(let j=0;j<n%p;j++)L[(t%4-1)/2].push(t);t*=p;n=Math.floor(n/p);}
    const opts=[L[0].length&&L[1].length?L[0][0]+L[1][0]:Infinity,...L.map(a=>a.length>=4?a.slice(0,4).reduce((x,y)=>x+y):Infinity)];
    const bound=Math.min(M,...opts);
    const exact=V.find(([k,c])=>c%BigInt(p)!==0n)?.[0]??M;
    A.equal(bound,exact);
    if(bound===M){predicted*=BigInt(p);A.equal(p===M-1||L[0].length===4&&L[1].length===0,true);}
    checks++;
  }
  A.equal(predicted,V.reduce((g,[k,c])=>gcd(g,c),0n));
}
console.log(checks+' exact cutoff and eight gcd checks.');