# Fault-tolerant prime banks for the stride-eight template winners

The [local-density census](https://github.com/eliottcassidy2000/math/blob/eff3dec5e35c851ea8a0ed8568022eb054aeda53/research/heraclitus_gilbreath_stride8_endpoint_local_density_and_prime_banks.md) identifies the winning reflection pair in both endpoint menus. Here each read returns the **exact number of legal start residues at one named prime**, and the goal is to decide whether the unknown template belongs to its menu's winning pair. This is not a comparison of truncated products: the reader may decode the whole vector and account for faults.

| Required distance d | 27-mark unrestricted: min primes (number of optimal banks) | 25-mark nearest-neighbor: min primes (number of optimal banks) |
|---|---:|---:|
| 1 (clean) | 2 (6) | 2 (2) |
| 2 (one erasure) | 4 (11) | 4 (21) |
| 3 (one wrong read) | 6 (3) | 6 (14) |
| 4 (one wrong plus one erased) | impossible | 8 (14) |
| 5 (two wrong) | impossible | 11 (4) |
| 6 | impossible | impossible |

At 27 marks the three one-error banks are {11,31,41,43,47,q} with q=59,67,73. The primes 11,41,43 cannot be omitted, because there are six losing templates that differ from the winner only there. At 25 marks one six-read bank is {13,17,19,29,31,89}; one two-error bank is {13,17,19,23,29,31,43,53,59,79,89}. A clean two-prime count-vector bank at 25, e.g. {19,29}, is a genuine improvement over the three primes needed to select by **product maximization**, precisely because a rival can have a larger partial product without being able to mimic the exact vector.

Proof: both reflected winners give the same vector. At a losing vector, the coordinates where it differs form a constraint set. For t arbitrary wrong values and s known erasures, all winner/loser transcripts are disjoint exactly when every constraint is hit at least d=2t+s+1 times. This follows by splitting the un-erased differences between the two possible error patterns. Primes beyond span 212 never distinguish these templates; identical and redundant larger constraints can be discarded. In the two menus the inclusion-minimal constraints number 12 and 10 respectively and involve 18 and 17 relevant primes. Size-d constraints force their entire support, then the exact replay enumerates all additional fixed reads up to the first feasible size. The impossibility rows come from a single full-vector distance obstruction.

```js
const gcd=(a,b)=>b?gcd(b,a%b):a;
const prime=p=>{for(let q=2;q*q<=p;q++)if(p%q===0)return false;return p>=2};
const P=Array.from({length:213},(_,i)=>i).filter(prime);
function templates(n,near){
 const A=new Map();
 for(let a=0;a<105;a++){
  const g=Array.from({length:n},(_,j)=>[0,2,4].filter(e=>gcd(a+8*j+e,105)===1));
  if(g.some(v=>!v.length))continue;
  function dfs(w){
   const j=w.length;
   if(j<n){for(const e of g[j])if(!near||!j||Math.abs(e-w[j-1])<=2)dfs([...w,e]);return;}
   const x=w.map((e,i)=>8*i+e-w[0]),s=P.map(p=>p-new Set(x.map(v=>v%p)).size);
   if(s.every(v=>v>0))A.set(x.join(),{s,S:s.reduce((a,b)=>a*BigInt(b),1n)});
  }
  dfs([]);
 }
 return [...A.values()].sort((x,y)=>x.S>y.S?-1:x.S<y.S?1:0);
}
const pop=x=>{let n=0;while(x){x&=x-1n;n++}return n};
function price(n,near){
 let A=templates(n,near),top=A[0], all=A.filter(x=>x.S<top.S);
 let F=[...new Set(all.map(x=>x.s.reduce((b,v,i)=>b|(v!==top.s[i]?1n<<BigInt(i):0n),0n)))];
 F=F.filter(x=>!F.some(y=>x!==y&&(x&y)===y));
 const J=P.map((p,i)=>[p,1n<<BigInt(i)]).filter(([,z])=>F.some(x=>x&z));
 const out=[];
 for(let d=1;d<=6;d++){
  if(F.some(x=>pop(x)<d)){out.push(null);continue;}
  const force=F.filter(x=>pop(x)===d).reduce((x,y)=>x|y,0n);
  const R=J.filter(([,z])=>!(z&force));let count=0,size=0,w=null;
  function dfs(i,k,b){
   if(!k){
    if(F.every(x=>pop(x&b)>=d)){count++;if(!w)w=J.filter(([,z])=>z&b).map(([p])=>p);}return;
   }
   for(let j=i;j<=R.length-k;j++)dfs(j+1,k-1,b|R[j][1]);
  }
  for(let k=0;!count&&k<=R.length;k++){size=pop(force)+k;dfs(0,k,force)}
  if(!w||w.length!==size)throw Error("no witness");
  out.push([size,count]);
 }
 return out;
}
if(JSON.stringify(price(27,false))!=="[[2,6],[4,11],[6,3],null,null,null]")throw Error("27");
if(JSON.stringify(price(25,true))!=="[[2,2],[4,21],[6,14],[8,14],[11,4],null]")throw Error("25");

```

This is a fault-tolerant readout for mathematical template classifications only, not a claim about new actual prime runs, tuple counts, or the Gilbreath wall.
