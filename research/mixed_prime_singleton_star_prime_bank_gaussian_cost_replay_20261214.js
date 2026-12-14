// Exact finite parity-distance audit. Node, no dependencies.
const primes=[];
for(let x=2;primes.length<120;x++) if(primes.every(p=>p*p>x||x%p!==0)) primes.push(x);
const total=primes.reduce((x,y)=>x+y,0), f=Array(total+1).fill(0n), g=Array(total+1).fill(0n);
f[0]=1n; g[0]=1n;
let top=0;
const rows=[];
for(let i=0;i<primes.length;i++){
  for(let j=0;j<=top;j++) g[j]+=f[j];
  for(let j=top;j>=0;j--) f[j+primes[i]]+=f[j];
  top+=primes[i];
  if(i<2) continue;
  const size=1n<<BigInt(i+1);
  let tail=size, clipped=0n, rightmostMedian=0;
  const eligible=[];
  for(let c=0;c<top;c++){
    tail-=g[c];
    if(tail*2n>=size) rightmostMedian=c+1;
    clipped+=tail;
    if(clipped%2n===1n) eligible.push(c+1);
  }
  let distance=Infinity;
  for(const c of eligible) distance=Math.min(distance,Math.abs(c-rightmostMedian));
  rows.push({rank:i+1,rightmostMedian,distance});
}
const worst=Math.max(...rows.map(r=>r.distance));
const ranks=rows.filter(r=>r.distance===worst).map(r=>r.rank);
if(worst!==3||String(ranks)!=="28,35") throw Error(JSON.stringify({worst,ranks}));
console.log(JSON.stringify({worst,ranks,rows},null,2));
