const P=[2n,3n,5n,7n,11n,13n,17n,19n,23n,29n,31n,37n,41n];
const A=240940299600n,N=293318625600n,B=321253732800n;
const best=new Map();
function enumerate(i,last,n,d){if(!best.has(d)||best.get(d)>n)best.set(d,n);for(let a=1,v=n*P[i];a<=last&&v<=B;a++,v*=P[i])enumerate(i+1,a,v,d*(a+1));}
enumerate(0,40,1n,1);
let max=0;const rec=[...best].sort((a,b)=>a[1]<b[1]?-1:1).filter(([d,n])=>{if(d<=max)return false;max=d;return true;});
const tail=rec.slice(-3).map(([d,n])=>[d,String(n)]);
if(JSON.stringify(tail)!==JSON.stringify([[4800,String(A)],[5040,String(N)],[5376,String(B)]]))throw Error('record');
if(!(N*N>A*B&&5040**2<4800*5376))throw Error('geometric-mean certificate');
console.log(tail);
