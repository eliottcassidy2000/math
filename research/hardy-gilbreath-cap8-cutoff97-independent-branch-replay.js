// Independent exclusion of cutoff 97 on the cap-eight 57-gap extremizer.
// Scope: standalone CRT adjacency guards, not actual consecutive primes.
const word="566678787876654566765432345676654566787876654543323456787", A=[0];
for(const h of word) A.push(A.at(-1)+Number(h));
const H=Array.from({length:319},(_,i)=>i).filter(x=>!A.includes(x));
const ALL=(1n<<BigInt(H.length))-1n;
function decide(T){
 const P=[];for(let p=3;p<=T;p+=2)if(P.every(q=>p%q))P.push(p);
 const M=P.map(p=>Array.from({length:p},(_,r)=>r).filter(r=>A.every(x=>x%p!==r))
  .map(r=>[r,H.reduce((s,x,i)=>s|(x%p===r?1n<<BigInt(i):0n),0n)]));
 const J=H.map((_,i)=>M.flatMap((V,j)=>V.filter(([r,b])=>b>>BigInt(i)&1n)
  .map(([r,b])=>[j,r,b,1n<<BigInt(j)])));
 let calls=0;const failed=new Set;
 function rec(R,U){
  if(!R)return true;
  calls++;
  const key=(R<<BigInt(P.length))|U;
  if(failed.has(key))return false;
  let best=null;
  for(let i=0,L=R;L;L>>=1n,i++)if(L&1n){
   const keep=J[i].filter(x=>!(x[3]&U));
   if(!keep.length){failed.add(key);return false;}
   if(!best||keep.length<best.length){best=keep;if(keep.length===1)break;}
  }
  for(const [j,r,m,b] of best)if(rec(R&~m,U|b))return true;
  failed.add(key);return false;
 }
 // Full assignments may include unused primes: adding an allowed guard
 // cannot harm coverage. A single endpoint-safe residue is thus forced.
 let U=0n,R=ALL;
 for(let j=0;j<P.length;j++)if(M[j].length===1){
  U|=1n<<BigInt(j);R&=~M[j][0][1];
 }
 // Only the uncovered mask R and spent prime mask U matter to the future.
 const feasible=rec(R,U);return {T,feasible,calls};
}
const ans=decide(97);
if(ans.feasible||ans.calls!==155593)throw Error(JSON.stringify(ans));
console.log(ans);
