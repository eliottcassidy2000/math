# All minimum-modulus guarded thirteen-site progressions fail below 2^64

The four 6/12-gap templates with at most four 12s have least complete guard modulus M=43#=13,082,761,331,670,030 by [the exact minimum-product result](https://github.com/eliottcassidy2000/math/blob/b3c10c3439286112f1ad627224f547d2869ead92/research/gilbreath-thirteen-site-minimum-crt-guard-modulus.md). The [phase census](https://github.com/eliottcassidy2000/math/blob/08e7d959fb458deeaa6b12ab339cda214a7a5381/research/gilbreath-43-primorial-exact-guard-phase-census.md) gives two outer shapes with 2,205 phases each and two middle shapes with 5,386 each. I independently enumerated these phases and tested **every one of their positive starts below 2^64**. None have all thirteen marked sites prime.

This is **not** a scan of every thirteen-site prime candidate below 2^64. It scans only the explicitly guarded phases at the minimum modulus. A consecutive-prime packet outside these phases could have its holes made composite in other ways. This result does not improve the [unrestricted finite cutoff of 50 trillion](https://github.com/eliottcassidy2000/math/blob/ac9f8e1678d04ed3ddfc1e272d206b3d05b83456/research/littlewood-gilbreath-four-exception-thirteen-through-fifty-trillion.md).

| Template | Minimum positive phase | Number of starts tested | After sieving marked sites by primes through 2048 | After base-2 witness screen |
|---|---:|---:|---:|---:|
| Outer | 15,466,392,885,473 | 3,109,058 | 377 | 0 |
| Reflected outer | 23,239,966,065,691 | 3,109,054 | 394 | 0 |
| Middle | 2,443,147,276,457 | 7,594,283 | 988 | 0 |
| Reflected middle | 2,369,624,103,787 | 7,594,290 | 1,023 | 0 |

The total is 21,406,685 **template/start pairs**; pairs from different templates are counted separately. Reflection at endpoint 96 transforms the even-offset set A to 96−A and the guarded phase a to −a−96 modulo M. It does **not** transfer primality between actual starts, so all four progression families are screened separately.

For the enumeration, primes are processed in increasing order. A full phase cannot assign a prime a guard mask contained in the union of the earlier masks: deleting that prime would preserve all hole coverage, contrary to the independently proved minimality of M. Residues remain distinguished even when they have identical mask effects. The exact mask search also uses a union bound on coverable holes and a sum of maximal future mark counts as safe pruning, not as existence tests. CRT is integrated along that search.

For each phase a, the sieve finds the forbidden values of k modulo each p≥47 for every marked a+kM+x using M's inverse modulo p. Each sieved value is larger than the dividing p because the smallest phase is above 10^12. The only remaining test is a base-2 strong compositeness witness using exact BigInt arithmetic. **No probable-prime result is used as a proof of primality**: each remaining start fails at some marked site, and a prime odd integer cannot fail the base-2 strong test. Thus the argument does not rely on a multi-base deterministic primality cutoff. Some marked values could exceed 2^64 by up to 96, which does not affect the compositeness implication.

Archive draws: [pinned Dickson guarding](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/dickson-consecutive-prime-packet-crt-guards.md) isolates the guarded residue class; [binary carry cylinders](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/binary-carry-cylinders-and-wheel-independent-widths.md) distinguish a low-coordinate cylinder from its free high parameter; and the [coarse modular mesh](https://github.com/eliottcassidy2000/math/blob/d7d08bab21d5d2f748c15be19b99751e81cf81c9/research/gilbreath_modular_mesh_height_decoder_sharp_exponent.md) emphasizes that inverting the stride is a coordinate operation, not a guarantee of a prime hit. The fixed-prime CRT certificate, parameter sweep, and arithmetic witnesses are separate checks.

## Exact replay
```js
const run=()=>{
const T=[[0,6,18,24,36,48,54,60,66,78,84,90,96],[0,6,12,24,30,42,54,60,66,72,84,90,96]];
const P=[3,5,7,11,13,17,19,23,29,31,37,41,43];
const pc=x=>{let z=0;while(x){x&=x-1n;z++;}return z;};
function calc(A){const holes=Array.from({length:47},(_,i)=>2*i+2).filter(x=>!A.includes(x));const U=P.map(p=>[p,Array.from({length:p},(_,i)=>i).filter(r=>A.every(x=>(x+r)%p!==0)).map(r=>[r,holes.reduce((b,x,i)=>(x+r)%p?b:b|(1n<<BigInt(i)),0n)]).filter(([,b])=>b)]);
 const cover=U.map(([p,R])=>R.reduce((s,[,x])=>s|x,0n));
 let nodes=0,leaves=0,min=null,max=null,mods=[],inv=[],phases=[];
 let a=2n;for(const [p] of U){mods.push(a);const q=BigInt(p);inv.push(Array.from({length:p},(_,i)=>BigInt(i)).find(x=>x*a%q===1n));a*=q;}
 const F=[];F[U.length]=0n;for(let i=U.length-1;i>=0;i--)F[i]=F[i+1]|cover[i];
 const W=[];
 function dfs(i,rem,b){
  nodes++;
  if((rem&F[i])!==rem)return;
  if(i===U.length){leaves++;phases.push(b);if(min===null||b<min){min=b;W[0]=S.slice();}if(max===null||b>max)max=b;return;}
  const k=pc(rem);let c=0;
  for(let j=i;j<U.length&&c<k;j++){let best=0;for(const [,m] of U[j][1])best=Math.max(best,pc(m&rem));c+=best;}
  if(c<k)return;
  for(const [r,m] of U[i][1])if(m&rem){const p=BigInt(U[i][0]);let s=((BigInt(r)-b)*inv[i])%p;if(s<0)s+=p;S.push(r);dfs(i+1,rem&~m,b+mods[i]*s);S.pop();}
 }
 const S=[];dfs(0,(1n<<BigInt(holes.length))-1n,1n);return {nodes,leaves,min:String(min),max:String(max),res:W[0],mod:String(a),phases};
}

const bound=1n<<64n;
const primez=[];for(let p=2;p<=2048;p++)if(primez.every(q=>p%q))primez.push(p);
const PP=primez.filter(x=>x>=47);
const mr=n=>{let d=n-1n,t=0;while(d%2n===0n){d/=2n;t++;}let a=2n,w=1n;while(d){if(d&1n)w=w*a%n;a=a*a%n;d>>=1n;}if(w===1n||w===n-1n)return true;for(let i=1;i<t;i++){w=w*w%n;if(w===n-1n)return true;}return false;};
function scan(A,B,mod){
 let tested=0,surv=0,mrCount=0,full=[],witnessMax=0;
 let inv=PP.map(p=>{let m=Number(mod%BigInt(p));for(let h=1;h<p;h++)if(h*m%p===1)return h;throw p;});
 const off=A.map(BigInt), K=Number((bound+mod-1n)/mod);
 for(const a of B){
  const sieve=new Uint8Array(K);
  for(let i=0;i<PP.length;i++){
   const p=PP[i],r=Number(a%BigInt(p)),b=inv[i];
   for(const O of A){const h=(p-(r+O)%p)*b%p;for(let j=h;j<K;j+=p)sieve[j]=1;}
  }
  for(let k=0;k<K;k++){const n=a+BigInt(k)*mod;if(n>=bound)break;tested++;
   if(sieve[k])continue;surv++;
   let j=0;while(j<off.length){mrCount++;if(!mr(n+off[j]))break;j++;}
   if(j===off.length)full.push(String(n));else witnessMax=Math.max(witnessMax,j);
  }
 }
 return {tested,surv,mrCount,full,witnessMax,minResidue:B.reduce((u,v)=>u<v?u:v).toString()};
}
return T.map(A=>{const C=calc(A),M=BigInt(C.mod), B=C.phases,R=A.map(x=>96-x).reverse(),RB=B.map(x=>(M-96n-x+M)%M);const {phases,...stats}=C;return [stats,scan(A,B,M),scan(R,RB,M)];});

};
const z=run();
for(const [i,row] of z.entries()) {
 if(row[0].leaves!==[2205,5386][i])throw "phase count";
 for(const r of row.slice(1))if(r.full.length)throw "marked survivor";
}
const rows=z.flatMap(r=>r.slice(1));
if(String(rows.map(r=>r.tested))!=="3109058,3109054,7594283,7594290"||
   String(rows.map(r=>r.surv))!=="377,394,988,1023")throw "sieve counts";
console.log(rows);
```
