# Full gap cap twelve: 165 sites, 32 templates, and 64 start classes

**Archive credit and stronger existing bound.** The [December 14 cap-twelve rook-fiber audit](https://github.com/eliottcassidy2000/math/blob/268a60c8426c45d4c4419481bfc9be60c3fd0403/research/gilbreath_cap_twelve_165_site_rook_20261214.md) already established the 165-site ceiling and 16 shapes modulo reversal. Its shared-core CRT certificate reaches 10^33, beyond this note's independent 10^30 check. The extra data computed here are the 64 named start addresses mod 61# and the explicit two-sided guard cutoff. 

This is an independent replay between the [cap-ten ceiling of 75](https://github.com/eliottcassidy2000/math/blob/8af715fc84b770d9d6c381744ec6458fc7ee5b87/research/gilbreath-gap-ten-seventy-five-and-three-deletions.md) and the [cap-fourteen ceiling of 253](https://github.com/eliottcassidy2000/math/blob/07e060470dcbb351308db82dcadd9b66d56e64ba/research/prime-run-gap-fourteen-admissible-ceiling-253.md), using the [delete-and-split finite reduction](https://github.com/eliottcassidy2000/math/blob/d5ac2404a39bad95223baffb66ce919d489da525/research/gilbreath-bounded-prime-runs-exact-finite-reduction-to-admissibility.md).

- **At most 165** actual consecutive primes can have every gap at most 12. A 38-prime run from 541 through 773 gives an unconditional lower bound.
- There are **32** normalized admissible extremizers, all of diameter **1066**, in 16 reflection pairs. They give **64 distinct start residues mod 61#**: one choice at every prime through 61 except 59, where each extremizer has two.
- Every extremizer, if prime at its marked sites and above 166, automatically has all its other sites composite, even in the full halo of 12 integers on either side. In fact the certificate for each of those unmarked sites uses a prime at most 61, and every extremizer has a site that first needs 61. Thus Dickson for any one full template would realize the cap, without separate composite guards.
- **No 165-prime run begins below 10^30**. After selecting the most restrictive progression filter from the primes 67 through 251, the exact scan of 9,343,556 candidate starts leaves none. In that finite range the actual upper bound is therefore 164. The global ceiling is unchanged.

## Why the computation is complete

Start with the units modulo 19#. The seam from 1 to 23 has length 22, so scan from 23 through 19#+1 to collect exactly one period. A late run stays inside one component of the unit tape cut at gaps above 12. If a normalized component covers all residues at a prime p, any admissible subrun must avoid one class. Delete each possible class in turn and split again. A 165-site target is never lost by dropping smaller components. If a surviving component is already admissible it witnesses its full size. At threshold 165 there are 18 base components, 94 distinct visited states, and precisely 32 admissible leaves, all of size 165. For points above 214 (the largest base component size), actual primes must pass every relevant wheel. The finite scan covers every run whose start is no greater than 214 through its first break, so there is no exception there.

For a global admissible extremizer S of length N, any omitted integer within its interval or up to one gap cap outside it can be adjoined without exceeding the gap cap. Hence S union that site is not admissible. A witness prime is at most N+1 and must see S in exactly p−1 classes; the new site fills the missing class. Any translate making all marked sites prime above p makes the new site divisible by p and composite. This gives a general reason that the longest admissible bounded-gap profiles need no extra guards. The fixed computation obtains the smaller uniform witness bound 61 and exact start classes.

## Replay (JavaScript)

~~~js
const assert=b=>{if(!b)throw Error("certificate mismatch");};
const primes=Array.from({length:250},(_,i)=>i+2)
 .filter(p=>!Array.from({length:Math.floor(Math.sqrt(p))-1},(_,i)=>i+2).some(q=>p%q===0));
const G=12,N=165,P=9699690,A=new Uint8Array(P),seen=new Set(),ext=new Map();
for(const p of primes.filter(p=>p<=19))for(let i=0;i<P;i+=p)A[i]=1;
let base=[],v=[],baseMax=0;
function flush(){baseMax=Math.max(baseMax,v.length);if(v.length>=N)base.push(v.map(x=>x-v[0]));v=[];}
for(let x=23;x<=P+1;x+=2)if(!A[x%P]){
 if(v.length&&x-v.at(-1)>G)flush();v.push(x);
}
flush();
function walk(v){
 const k=v.join();if(seen.has(k))return;seen.add(k);
 const p=primes.find(p=>p>19&&p<=v.length&&new Set(v.map(x=>x%p)).size===p);
 if(p===undefined){ext.set(k,v);return;}
 for(let r=0;r<p;r++){
  let w=[];const cut=()=>{if(w.length>=N)walk(w.map(x=>x-w[0]));w=[];};
  for(const x of v)if(x%p!==r){if(w.length&&x-w.at(-1)>G)cut();w.push(x);}
  cut();
 }
}
base.forEach(walk);
assert(baseMax===214&&base.length===18&&seen.size===94&&ext.size===32);
let classes=[],M;
for(const [k,S] of ext){
 assert(S.length===N&&S.at(-1)===1066);
 const refl=S.map((_,i)=>1066-S[N-1-i]).join();
 assert(k!==refl&&ext.has(refl));
 let W=[0n];M=1n;
 const wheels=primes.filter(p=>p<=61).map(p=>[p,new Set(S.map(x=>x%p))]);
 for(const [p,r] of wheels){
  assert(p-r.size===(p===59?2:1));
  let next=[];
  for(const a of W)for(let j=0;j<p;j++){
   const b=a+BigInt(j)*M;
   if(!r.has((p-Number(b%BigInt(p)))%p))next.push(b);
  }
  W=next;M*=BigInt(p);
 }
 assert(W.length===2);for(const a of W)classes.push([a,S]);
 let guard=0,marks=new Set(S);
 for(let x=-12;x<=1078;x++)if(!marks.has(x)){
  const w=wheels.find(([p,r])=>r.size===p-1&&!r.has((x%p+p)%p));
  assert(w!==undefined);guard=Math.max(guard,w[0]);
 }
 assert(guard===61);
}
assert(M===117288381359406970983270n&&new Set(classes.map(([s])=>s.toString())).size===64);
let checked=0,surv=0;const H=10n**30n;
for(const [a,S] of classes){
 const T=Number((H-1n-a)/M);assert(Number.isSafeInteger(T));
 const filters=primes.filter(p=>p>61).map(p=>{
  const allowed=new Uint8Array(p).fill(1);
  const am=Number(a%BigInt(p)),mm=Number(M%BigInt(p));let inv=1;
  while(mm*inv%p!==1)inv++;
  for(const v of S)allowed[(((-am-v)*inv)%p+p)%p]=0;
  return {p,allowed,n:allowed.reduce((s,b)=>s+b,0)};
 }).sort((a,b)=>a.n/a.p-b.n/b.p);
 const [f,...rest]=filters;
 for(let r=0;r<f.p;r++)if(f.allowed[r])for(let t=r;t<=T;t+=f.p){
  checked++;if(rest.every(({p,allowed})=>allowed[t%p]))surv++;
 }
}
assert(checked===9343556&&surv===0);
const B=10000000,sieve=new Uint8Array(B+1);
for(let p=2;p*p<=B;p++)if(!sieve[p])for(let x=p*p;x<=B;x+=p)sieve[x]=1;
let prev=0,first=2,len=0,best=[0],earlyClosed=false;
for(let p=2;p<=B;p++)if(!sieve[p]){
 if(p-prev>G){if(first<=214&&p>214)earlyClosed=true;first=p;len=0;}
 len++;if(len>best[0])best=[len,first,p];prev=p;
}
assert(earlyClosed&&best.join()==="38,541,773");
~~~

The 32 templates and 64 starts are wheel objects. The finite-height exclusion does not assert anything about an extremizer's occurrence above the tested range.
