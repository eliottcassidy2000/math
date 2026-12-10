// Exhaustive unit branch at the full deciding residue precision.
const M=81;
const mod=x=>((x%M)+M)%M;
const units=Array.from({length:M},(_,i)=>i).filter(x=>x%3);
const squares=Array.from({length:M},(_,i)=>i).filter(x=>x%3===1);
const inv=x=>units.find(y=>x*y%M===1);
function test(N,P){
  if((P*P)%9!==1)return (N-2-P*P)%9===0;
  if(N%9!==3)return false;
  const Delta=N**3-27*P**2;
  if(Delta%2187===0)return true;
  return Delta%243===0&&((Delta/243)%3+3)%3===1||
         Delta%729===0&&((Delta/729)%3+3)%3===2;
}
let counts={};
for(let P of units){
  const R=mod(P*P), reached=new Set;
  for(let x of squares)for(let y of squares)reached.add(mod(x+y+R*inv(mod(x*y))));
  for(let N=0;N<M;N++)if(reached.has(N)!==test(N,P))throw Error(JSON.stringify({N,P}));
  counts[R%9]=(counts[R%9]||0)+reached.size;
}
if(JSON.stringify(counts)!==JSON.stringify({1:90,4:162,7:162}))throw Error(JSON.stringify(counts));
console.log(JSON.stringify(counts));
