# All sharp-cutoff stride-eight classes fail their first million periods

[Gauss's sharp cutoff](https://github.com/eliottcassidy2000/math/blob/152db7ad5505fb6cc57b895b40e6520c0db740be/research/gilbreath-stride-eight-sharp-largest-crt-guard-prime.md) shows that the largest CRT guard can be 43, but not 41, to cover all skipped odd sites of either stride-eight endpoint. Here we count **all** such classes and sieve the marked sites themselves.

Use the exact [160 endpoint templates](https://github.com/eliottcassidy2000/math/blob/86f2375fe2d2ec46518bd3276028efd9b7e08010/research/gilbreath-stride-eight-fourteen-actual-primes-and-extremal-template-census.md). After normalizing the first mark to offset zero, let X be the marked *half*-addresses. An odd start a and guard p give the half-address residue `r=−a/2 mod p`. A safe residue misses every x∈X; it covers all skipped half-addresses in that class. Each prime may take one safe residue.

| Endpoint | Eligible templates | Total distinct start classes | Smallest positive start representative |
|---|---:|---:|---:|
| 27 unrestricted | 8 | 68 | 273,569,804,626,861 |
| 25 nearest-neighbor | 6 | 46 | 217,343,170,175,897 |

Every successful cover through 43 uses **all thirteen** odd primes through 43. In particular the full modulus for each of the listed classes is M=13,082,761,331,670,030 including parity. This necessity refers to the sharp cutoff only; [Hart's smaller-modulus 25-mark certificate](https://github.com/eliottcassidy2000/math/blob/0f5efcf423f585a745624133b199d2d2c885a861/research/gilbreath-stride-eight-extremal-templates-minimum-crt-modulus.md) leaves that cutoff.

For **every** class a₀ (chosen in [0,M)), none of the first million starts a₀+jM, 0≤j<10⁶, has all its marks prime. One marked address always has a proper prime divisor over 43 and at most **2969** for the 27-menu and at most **1993** for the 25-menu. Those values are the exact largest *first rejecting guard* observed by scanning increasing primes in these finite ranges. Even at j=0 every class fails, then by primes ≤89 and ≤83 respectively. The starts dwarf all these divisors; the rejection is a compositeness proof, not a probable-prime test.

**Scope:** This excludes endpoint runs that admit a full through-43 certificate at that start, up to the common bound M·10⁶. The residues of an actual consecutive-prime endpoint need not admit such a certificate: its intervening composites may have other prime divisors. Thus this does not give an unrestricted prime-run exclusion through that height, nor a bound on the leading Gilbreath wall.

## Exact replay

For a template, branch on an uncovered hole with fewest choices. Remember the prime spent once a residue is chosen. Memoize only dead states; two successful paths may cover the same holes with different residues, and those are counted separately after deduplicating the full guard vector. At a leaf require all thirteen guards present (the assertion verifies none can be omitted). On each progression, marked address a₀+2h+jM is divisible by q>43 iff j≡−(a₀+2h)/M mod q. There is no integer factorization step, only the forbidden j residues; all arithmetic that sets up CRT uses BigInt. The resulting sieve counts actual compositeness on the chosen starts.

The three archive moves are [fixed-frame residue tracking](https://github.com/eliottcassidy2000/math/blob/6269caf335ecdf4a33e344b4e8b5e81314f2bc9a/research/mondrian-valuation-deletion-adjacency-all-primes-and-depths.md), [one-guard forced-position checks](https://github.com/eliottcassidy2000/math/blob/e75a3a6bd56cac7bc4ff80b4d8f366ff3d666f22/research/gilbreath-one-prime-drift-switch-ceiling.md), and [unpooled marked return audits](https://github.com/eliottcassidy2000/absolute-shtuka/blob/1882cf39477e68f642437f05b67911587c8c238c/sources/project11-binary-tournament-unordered-shore-deletion-audit.md). They motivate distinguishing the witness phase, the guard bank, and the surviving carrier.

```js
const gg=(a,b)=>b?gg(b,a%b):a,gcd=(a,b)=>gg(Math.abs(a),Math.abs(b));const guards=[3,5,7,11,13,17,19,23];
function layouts(n,near){
 const m=new Map();let calls=0, wheel=0, adm=0;
 for(let a=0;a<105;a++){
  const masks=Array.from({length:n},(_,j)=>[0,2,4].filter(e=>gcd(a+8*j+e,105)===1)); if(masks.some(l=>!l.length))continue;
  function rec(w){
   calls++;
   if(w.length===n){
    wheel++;
    const x=w.map((e,i)=>8*i+e-w[0]);
    if(guards.some(p=>new Set(x.map(z=>z%p)).size===p))return;
    adm++;
    const key=x.join();if(!m.has(key))m.set(key,{x,w,a});
    return;
   }
   for(const e of masks[w.length])if(!near||w.length===0||Math.abs(w.at(-1)-e)<=2)rec([...w,e]);
  }
  rec([]);
 }
 let hist={}, rev=0;
 for(const {x,w} of m.values()){
  const sw=w.slice(1).reduce((j,e,i)=>j+(e!==w[i]),0), big=w.slice(1).reduce((j,e,i)=>j+(Math.abs(e-w[i])===4),0);(hist[sw+","+big]??=0);hist[sw+","+big]++;
  if(x.map(e=>x.at(-1)-e).reverse().join()===x.join())rev++;
 }
 return {n,near,calls,wheel,adm,distinct:m.size,hist,rev,first:[...m.values()]};
}
const shapes=[layouts(27,false),layouts(25,true)];

const P=[3,5,7,11,13,17,19,23,29,31,37,41,43];
function enumcert(x){
 const good=new Set(x),H=Array.from({length:x.at(-1)+1},(_,i)=>i).filter(i=>!good.has(i)),bits=H.map((_,i)=>1n<<BigInt(i)),lists=H.map(()=>[]),certs=new Map();
 for(let j=0;j<P.length;j++){
  const p=P[j],goodr=new Set(x.map(z=>z%p)),m=1<<j,v=Array(p).fill(0n);
  H.forEach((h,i)=>{if(!goodr.has(h%p))v[h%p]|=bits[i]});
  H.forEach((h,i)=>{if(v[h%p])lists[i].push({j,p,r:h%p,m,w:v[h%p]})});
 }
 const dead=new Set();
 function rec(M,I,q){
  if(!M){if(I!==((1<<P.length)-1))throw Error("Unexpected skip");let s=q.slice().sort((a,b)=>a[0]-b[0]);certs.set(s.map(a=>a[1]).join(),s);return true}
  const key=M.toString(32)+":"+I;if(dead.has(key))return false;
  let cand=null;
  for(let i=0;i<H.length;i++)if(M&bits[i]){
   const L=lists[i].filter(a=>!(I&a.m));if(!L.length){dead.add(key);return false};if(!cand||L.length<cand.length)cand=L;
  }
  let ok=false;
  for(const a of cand)if(rec(M&~a.w,I|a.m,[...q,[a.j,a.r]]))ok=true;
  if(!ok)dead.add(key);return ok;
 }
 rec((1n<<BigInt(H.length))-1n,0,[]);
 function crt(s){
  let v=1n,m=2n;
  for(const [j,r] of s){const p=BigInt(P[j]);while((v+2n*BigInt(r))%p!==0n)v+=m;m*=p}
  return v;
 }
 const a=[...certs.values()].map(crt).sort((x,y)=>x<y?-1:x>y?1:0);
 return {count:a.length,first:String(a[0]),last:String(a.at(-1)),a:a.map(String)}
}

function isprime(p){for(let q=2;q*q<=p;q++)if(p%q===0)return false;return p>=2}
const ps=Array.from({length:4000},(_,i)=>i).filter(p=>p>43&&isprime(p));
const M=13082761331670030n;
function bounded(g,N){
 let remaining=0, maxFirst=0, total=0, example=null;
 for(const {x,res} of g)for(const s of res.a){
  total++;
  const a=BigInt(s);
  const masks=ps.map(p=>{
   const u=Number(a%BigInt(p)),v=Number(M%BigInt(p)),z=new Uint8Array(p);
   let inv=1;while(inv*v%p!==1)inv++;
   for(const h of x)z[((p-(u+2*h)%p)*inv)%p]=1;
   return z;
  });
  for(let j=0;j<N;j++){
   let z=0;for(;z<ps.length;z++)if(masks[z][j%ps[z]])break;
   if(z===ps.length){remaining++;if(!example)example=[s,j];}
   else if(ps[z]>maxFirst)maxFirst=ps[z];
  }
 }
 return {total,remaining,maxFirst,example};
}

const replay=shapes.map(g=>g.first.map(({x})=>({x:x.map(z=>z/2),res:enumcert(x.map(z=>z/2))})).filter(z=>z.res.count>0));
if(replay.map(g=>g.length).join()!=="8,6")throw Error("templates");
for(let i=0;i<2;i++){
 const g=replay[i],ss=g.flatMap(z=>z.res.a),un=new Set(ss);
 if(un.size!==ss.length)throw Error("duplicate");
 const first=ss.map(BigInt).reduce((a,b)=>a<b?a:b);
 if(first!==[273569804626861n,217343170175897n][i])throw Error("first");
}
const results = replay.map(g=>bounded(g,1000000));
if(results.map(a=>[a.total,a.remaining,a.maxFirst].join()).join(";")!=="68,0,2969;46,0,1993")throw Error(JSON.stringify(results));
console.log(results);
```
