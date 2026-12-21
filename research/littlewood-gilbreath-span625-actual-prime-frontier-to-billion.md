# Actual-prime span-625 frontier through one billion

**Finite exact sieve census.** The [admissible-carrier minimum for every cap](https://github.com/eliottcassidy2000/math/blob/6083c767538dc6df63aff29329c0595e446c03e5/research/shannon-gilbreath-all-cap-shortest-carrier-four-prime-core.md) permits omission of wheel survivors. Here retain **every actual prime** between endpoints x and x+1250, with x≡527 mod 1155 and both endpoints at most 10^9. The cap is half the maximum consecutive gap within that complete prime block. Both endpoints count as sites.

There are exactly **25,292** endpoint pairs. The smallest observed cap is 16, attained only by 5147→6397 with 149 sites. The smallest observed site count is 41, attained exactly twice: roots 903034967 at cap 63 and 978978527 at cap 96. The table lists each strict improvement in the minimum number of sites as cap is increased:

| Cap | Finite actual-prime minimum sites | Admissible-carrier minimum | One actual root |
|---:|---:|---:|---:|
| 16 | 149 | 43 | 5147 |
| 17 | 113 | 43 | 53657 |
| 18 | 82 | 37 | 26489297 |
| 21 | 68 | 33 | 916375217 |
| 22 | 65 | 31 | 106493837 |
| 23 | 62 | 31 | 260284397 |
| 24 | 58 | 29 | 236380517 |
| 27 | 56 | 25 | 307863467 |
| 29 | 54 | 24 | 836719487 |
| 30 | 51 | 23 | 221959187 |
| 32 | 49 | 22 | 723843647 |
| 35 | 48 | 20 | 807243887 |
| 38 | 47 | 18 | 446119277 |
| 39 | 45 | 18 | 498553967 |
| 55 | 44 | 13 | 518396867 |
| 57 | 42 | 13 | 474104927 |
| 63 | 41 | 12 | 903034967 |

The **least excess is 27 sites** over the admissible minimum at the actual block's own cap. Exactly two roots attain that excess: 723843647 (cap 32, 49 vs. 22) and 498553967 (cap 39, 45 vs. 18). This is a measured separation over the stated finite scan, not an obstruction to Dickson or a lower bound for all primes. For comparison, the cap-seven wheel carrier has 111 sites; no actual endpoint pair in this range has cap below 16 at all.

## Conditional equality without the finite cutoff

Fix any one of the cited all-prime admissible minimizers (its full physical offsets lie in [0,1250]). Assign a different prime above 1250 to each skipped odd offset and fix the root phase to make that site divisible. Each such fresh prime hits its own offset only. For the base wheel keep the original phase; at other primes up to the number of retained sites choose any residue avoiding all retained offsets, which exists by admissibility. CRT then gives one progression. The retained linear forms are admissible: prescribed primes divide the common step and avoid the retained constants, and the other primes exceed the number of forms. For sufficiently large parameters the designated divisors are proper. Dickson's conjecture would therefore give infinitely many **actual consecutive-prime occurrences** attaining the admissible minimum for each cap, by applying it to that one progression. The 27-site separation is finite, and the minimum remains unproved for actual unbounded primes.

## Replay

The scan uses odd segments with a 1250-integer right halo. Indeed x must be odd and thus equals 527 modulo 2310. Each candidate left endpoint is processed once, and primality anywhere in its closed interval is determined by marking all odd multiples of primes up to the square root of that segment's end. No prime gaps or initial prefix are assumed. Trial division independently reproduces the five witness blocks below.

```js
function scan(N){

const small=new Uint8Array(1+Math.floor(Math.sqrt(N)));
let ps=[];
for(let p=3;p<small.length;p+=2)if(!small[p]){ps.push(p);for(let j=p*p;j<small.length;j+=2*p)small[j]=1;}
const hist=new Map();let tot=0;
function add(g,n,x){
 const l=hist.get(g)??{n,num:0,x,count:0,last:0};l.num++;if(n<l.n){l.n=n;l.count=0;l.x=x;}if(n===l.n){l.count++;l.last=x;}hist.set(g,l);
}
const span=8000000;
for(let lo=1;lo<=N;lo+=span){
 let last=Math.min(lo+span-1,N-1250),hi=Math.min(N,last+1250);
 if(last<lo)break;
 let a=new Uint8Array(((hi-lo)>>1)+1);
 for(let p of ps){if(p*p>hi)break;let start=Math.max(p*p,Math.ceil(lo/p)*p);if(!(start&1))start+=p;for(let j=(start-lo)>>1;j<a.length;j+=p)a[j]=1;}
 let q=527+Math.max(0,Math.ceil((lo-527)/2310))*2310;
 for(;q<=last;q+=2310){const x=(q-lo)>>1,y=x+625;if(a[x]||a[y])continue;
  let t=x,n=1,g=0;for(let j=x+1;j<=y;j++)if(!a[j]){g=Math.max(g,j-t);t=j;n++;}
  tot++;add(g,n,q);
 }
}
return {N,tot,h:[...hist].sort(([a],[b])=>a-b)};
}
const r=scan(1000000000),theo=(g)=>g<25?
 [111,92,78,74,64,58,56,50,46,43,43,37,37,35,33,31,31,29][g-7]:
 [625,313,209,158,126,105,90,80,71,64,58,54,50,46,43,41,38,36,34,33,31,30,29,27,27,26,25].findIndex(x=>x<=g)+2;
let n=Infinity,table=r.h.filter(([g,o])=>{if(o.n>=n)return false;n=o.n;return true;}).map(([g,o])=>[g,o.n,theo(g),o.x]);
if(r.tot!==25292||JSON.stringify(table)!=="[[16,149,43,5147],[17,113,43,53657],[18,82,37,26489297],[21,68,33,916375217],[22,65,31,106493837],[23,62,31,260284397],[24,58,29,236380517],[27,56,25,307863467],[29,54,24,836719487],[30,51,23,221959187],[32,49,22,723843647],[35,48,20,807243887],[38,47,18,446119277],[39,45,18,498553967],[55,44,13,518396867],[57,42,13,474104927],[63,41,12,903034967]]")throw Error("frontier");
let extra=Math.min(...r.h.map(([g,x])=>x.n-theo(g)));
if(extra!==27||r.h.filter(([g,x])=>x.n-theo(g)===extra).map(([g,x])=>x.x).join()!=="723843647,498553967")throw Error("excess");
let low=Math.min(...r.h.map(([g,o])=>o.n));
if(low!==41||r.h.filter(([g,o])=>o.n===low).reduce((a,[g,o])=>a+o.count,0)!==2)throw Error("minimum");
const prime=x=>{if(x%2===0)return x===2;for(let q=3;q*q<=x;q+=2)if(x%q===0)return false;return x>1;};
const facts=[[5147,149,16,5147,6397],[53657,113,17,53657,54907],[26489297,82,18,26489297,26490547],[903034967,41,63,903034967,903036217],[978978527,41,96,978978527,978979777]];
for(let [x,n,g,l,h] of facts){
 let X=Array.from({length:626},(_,i)=>x+2*i).filter(prime);
 if(X.length!==n||X[0]!==l||X.at(-1)!==h||Math.max(...X.slice(1).map((p,i)=>(p-X[i])/2))!==g)throw Error("trial witness");
}
```
