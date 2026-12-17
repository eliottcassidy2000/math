# Count all consecutivity certificates, not just the smallest guard

The [largest-guard result](https://github.com/eliottcassidy2000/math/blob/152db7ad5505fb6cc57b895b40e6520c0db740be/research/gilbreath-stride-eight-sharp-largest-crt-guard-prime.md) first permits the 27-mark and 25-mark nearest-neighbor stride-eight menus at prime cutoff 43. Their entire sets of certified odd start classes are still tiny, and *different templates can produce very different numbers of classes*.

| Last guard | 27-mark distinct classes | 25-mark no-jump distinct classes | Best single template, respectively |
|---|---:|---:|---:|
| 43 | 68 | 46 | 24, 9 |
| 47 | 8,424 | 5,972 | 1,956, 1,111 |

The period is twice the product of the listed odd primes. At cutoff 43 every successful cover actually uses every odd guard (no completed assignment has a free prime). At 47 some covers do leave free primes, so multiplying counts of partial certificates would give wrong totals: distinct completions must be deduplicated. The two menus give disjoint classes, even across the same start. More strongly, the 3/5/7 wheel alone makes a 27-mark candidate require a full-width jump in its first 25 labels. Thus actual prime runs starting at the same first prime cannot realize both extrema.

The best reflection pair by *pure marked-tuple* singular series from [the local-density ranking](https://github.com/eliottcassidy2000/math/blob/eff3dec5e35c851ea8a0ed8568022eb054aeda53/research/heraclitus_gilbreath_stride8_endpoint_local_density_and_prime_banks.md) is not the certified-count winner. At 47 its individual templates get just 50 and 32 classes respectively. If the prime-tuples asymptotic is assumed for the certified classes, the shape score at fixed cutoff is proportional to
```
count(shape) × product_(47<p≤127) (p − number of marked residue classes mod p).
```
Larger primes see the same number of distinct addresses on every shape in a given menu. The certified-count winners also maximize this score, by about 39.12 and 33.55 over the respective unconditioned marked-tuple winning shapes. These comparisons concern **explicitly certified classes**, not the unrestricted distribution of actual consecutive-prime runs.

## Exact cover enumeration

Each legal prime-residue choice is a set of holes; one choice per prime is allowed. Branch on the uncovered hole with fewest remaining choices. Every feasible full CRT vector contains at least one such choice, so each successful vector appears along some branch. On a completed leaf fill every unused prime with any legal residue. Deduplicate the resulting full vectors. Within either menu distinct shapes cannot share a vector: were the two endpoints unequal, the longer template would have to contain all selected sites up to the shorter endpoint and would already use up its entire quota there; equal endpoints force identical middle sites. For different menus apply the first-25 wheel test. This is a finite certificate, not a prime realization.

```js
function prime(p){for(let q=2;q*q<=p;q++)if(p%q===0)return false;return p>=2;}
const gcd=(a,b)=>b?gcd(b,a%b):a, primes=Array.from({length:130},(_,i)=>i).filter(x=>x>=3&&prime(x));
function templates(n,near){
 const M=new Map();
 for(let a=0;a<105;a++){
  const A=Array.from({length:n},(_,j)=>[0,1,2].filter(e=>gcd(a+8*j+2*e,105)===1));if(A.some(x=>!x.length))continue;
  function go(w){let j=w.length;if(j<n){for(const e of A[j])if(!near||!j||Math.abs(e-w[j-1])<=1)go([...w,e]);return;}
   const x=w.map((e,i)=>4*i+e-w[0]);if(primes.every(p=>new Set(x.map(z=>z%p)).size<p))M.set(x.join(),x);}
  go([]);
 }
 return [...M.values()];
}
function exact(x,K){
 const P=primes.filter(p=>p<=K), H=Array.from({length:x.at(-1)+1},(_,i)=>i).filter(i=>!x.includes(i));
 const bit=H.map((_,i)=>1n<<BigInt(i)),bank=H.map(()=>[]),allow=[];
 for(let i=0;i<P.length;i++){
  const p=P[i],occ=new Set(x.map(h=>h%p)), cover=Array(p).fill(0n);
  allow.push(Array.from({length:p},(_,j)=>j).filter(j=>!occ.has(j)));
  H.forEach((h,j)=>{if(!occ.has(h%p))cover[h%p]|=bit[j];});
  H.forEach((h,j)=>{if(cover[h%p])bank[j].push([i,h%p,cover[h%p]]);});
 }
 const partial=new Set(),A=Array(P.length).fill(-1);
 function go(M,B){
  if(!M){partial.add(A.join());return;}
  let best=null;
  for(let i=0;i<H.length;i++)if(M&bit[i]){
   const q=bank[i].filter(([k])=>!(B>>k&1));
   if(!q.length)return;
   if(!best||q.length<best.length)best=q;
   if(q.length===1)break;
  }
  for(const [i,r,m] of best){A[i]=r;go(M&~m,B|(1<<i));A[i]=-1;}
 }
 go((1n<<BigInt(H.length))-1n,0);
 const full=new Set();
 function fill(w,i){
  if(i===w.length){full.add(w.join());return;}
  if(w[i]>=0){fill(w,i+1);return;}
  for(const r of allow[i]){w[i]=r;fill(w,i+1);}w[i]=-1;
 }
 for(const w of partial)fill(w.split(",").map(Number),0);
 if(K===43&&[...partial].some(x=>x.includes("-1")))throw Error("free prime");
 return full;
}
const sets=[[27,false],[25,true]].map(([n,b])=>templates(n,b));
const results=[];
for(const K of [43,47])for(const S of sets){
 const R=S.map(x=>exact(x,K)), U=new Set(R.flatMap(x=>[...x]));
 if(U.size!==R.reduce((n,x)=>n+x.size,0))throw Error("not disjoint");
 results.push([U.size,Math.max(...R.map(x=>x.size))]);
}
if(JSON.stringify(results)!=="[[68,24],[46,9],[8424,1956],[5972,1111]]")throw Error(results);
for(let a=0;a<105;a++){
 const W=Array.from({length:27},(_,j)=>[0,1,2].filter(e=>gcd(a+8*j+2*e,105)===1));
 if(W.some(x=>!x.length))continue;
 let m=W[0];for(let j=1;j<25;j++)m=W[j].filter(k=>m.some(p=>Math.abs(k-p)<=1));
 if(m.length)throw Error("common prefix");
}
```
