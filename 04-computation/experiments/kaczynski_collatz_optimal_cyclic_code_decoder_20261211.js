
const gcd=(a,b)=>b?gcd(b,a%b):a;
const pow=(x,n)=>x**BigInt(n);
let seenTotal=0;
for(const [a,b] of [[3,1],[3,2],[5,2],[7,3],[7,4],[10,3]])for(let n=2;n<=5;n++){
 const A=BigInt(a),B=BigInt(b),Q=pow(A,n)-pow(B,n);
 if(gcd(A,B)!==1n)throw Error("coprimality");
 const W=Array.from({length:n},(_,i)=>pow(A,i)*pow(B,n-1-i)%Q);
 const h=new Uint32Array(Number(Q)), seen=new Uint32Array(Number(Q));
 function go(i,x,marked){if(i===n){if(marked)h[Number(x%Q)]++;else if(x%Q===0n)seen[0]++;return;}
  for(let z=0;z<a;z++)go(i+1,x+BigInt(z)*W[i],marked||z>=b);
 }
 go(0,0n,false);
 if(h.some(r=>r!==1)||seen[0]===0)throw Error("noncanonical cell");
 if(pow(B,n)+1n<pow(A,n-1)){
  const g=new Set();
  function short(i,x){if(i===n){g.add(Number(x%Q));return;}for(let j=0;j<(i===0?a-1:a);j++)short(i+1,x+BigInt(j)*W[i]);}
  short(0,0n);if(BigInt(g.size)>=Q-1n)throw Error("short cover");
 }
 seenTotal+=h.length;
}
const A=2n**180n,B=3n**86n;
if(A**4n<=B**5n+1n)throw Error("literal threshold");
console.log(seenTotal+" unique canonical digit buckets");

let decoderCases=0,maxCarries=0;
for(const [a,b] of [[3,1],[5,2],[7,3],[10,3]])for(let n=2;n<=4;n++){
 const A=BigInt(a),B=BigInt(b),C=A-B,Q=pow(A,n)-pow(B,n);
 const W=Array.from({length:n},(_,i)=>pow(A,i)*pow(B,n-1-i)%Q),P=Array.from({length:n},(_,i)=>pow(A,n-1-i)*pow(B,i));
 for(let x=0n;x<Q;x++){
  const z=P.map(v=>x*v/Q),d=z.map((a,i)=>(i===0?x:0n)-A*a+B*z[(i+n-1)%n]+C),queue=[];
  for(let i=0;i<n;i++)if(d[i]>=A)queue.push(i);
  for(let head=0;head<queue.length;head++){
    const i=queue[head],j=(i+1)%n;d[i]-=A;
    const high=d[j]>=A;d[j]+=B;if(!high&&d[j]>=A)queue.push(j);
  }
  if(queue.length>n||new Set(queue).size!==queue.length)throw Error('more than one carry');
  if(d.every(z=>z>=C))for(let i=0;i<n;i++)d[i]-=C;
  if(d.some(v=>v<0n||v>=A)||d.every(v=>v>=C)||((d.reduce((s,v,i)=>s+v*W[i],0n)-x*W[0])%Q!==0n))throw Error('decoder');
  decoderCases++;maxCarries=Math.max(maxCarries,queue.length);
 }
}
if(seenTotal!==152716||decoderCases!==14520||maxCarries!==4)throw Error('check tally');console.log({decoderCases,maxCarries});
