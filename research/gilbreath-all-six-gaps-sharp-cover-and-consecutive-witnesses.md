# All six gaps of the cap-18 prefix: sharp CRT covers and actual consecutive primes

The [sixth-gap calculation](https://github.com/eliottcassidy2000/math/blob/698fc6d7af3f2507e29af547c4ac7d20afe9d970/research/gilbreath-sixth-gap-sharp-divisor-cutoffs.md) left the first five gaps uncontrolled. The same two translations admit a simultaneous certificate for **all six gaps**. Each translated gap sequence actually occurs among **seven consecutive primes**, as follows.

| Half-gap translation a | Six full gaps | Sharp largest divisor for the full cover | First prime in a certified example |
|---|---|---:|---:|
| 3 | 6, 10, 20, 22, 6, 42 | **43** | **10631982430090714327513** |
| 6 | 12, 16, 26, 28, 12, 48 | **53** | **17580100174820517402163399** |

The sharp caps are for CRT coverage of every interior integer by a named prime divisor while avoiding all seven marks; neither asserts that the displayed start is the smallest occurrence. This is a finite consecutive realization of these prefixes, not the entire reflected flag or Gilbreath's conjecture.

## Full gap covers and prime endpoints

Use half-offsets j from the first prime, so the odd candidates are x+2j. The six half-gaps are a+(0,2,7,8,0,18). For each odd p at most one j residue is cleared and it must avoid the seven marked half-offsets. The table of [p,residue] pairs below covers every unmarked j before the seventh mark. Positions at odd full offsets from the start are even and need no further certificate. For a=3 the covering progression is x≡1695921099377383 mod 13082761331670030, and its displayed witness occurs at index 812671. For a=6 it is x≡8990934256532743819 mod 32589158477190044730, and its displayed witness occurs at index 539446. We searched those progressions, pre-sieving the marks at additional small primes; the proof needs only the final certificate.

The endpoint verifier uses the threshold from [Sorenson–Webster, *Strong Pseudoprimes to Twelve Prime Bases*](https://arxiv.org/abs/1509.00864): below the first 13-base strong pseudoprime, passing the first 13 prime bases proves primality. The a=3 marks and all prime factors displayed in the a=6 Pocklington certificates lie below this threshold. For the a=6 endpoints themselves, the factorization of n−1 and one witness for each distinct prime factor certify primality, without applying a probable-prime test beyond its proven range.

```js
function modpow(a,b,n){let w=1n;for(;b;b>>=1n){if(b&1n)w=w*a%n;a=a*a%n;}return w;}
const bases=[2n,3n,5n,7n,11n,13n,17n,19n,23n,29n,31n,37n,41n,43n,47n];
function test(n){if(n<2n)return false;for(const p of bases)if(n%p===0n)return n===p;
let d=n-1n,k=0;for(;d%2n===0n;d/=2n)k++;
for(let p of bases){let x=modpow(p,d,n);if(x===1n||x===n-1n)continue;let j=1;for(;j<k;j++){x=x*x%n;if(x===n-1n)break;}if(j===k)return false;}return true;}
const gcd=(a,b)=>b?gcd(b,a%b):a;
const bound=3317044064679887385961981n;
function proven(n){
 if(n>=bound)throw Error('above deterministic bound');
 return test(n);
}
const DATA=[["17580100174820517402163399",["2","3","41","71","28090591","35831666984033"],["3","2","2","2","2","2"]],["17580100174820517402163411",["2","3","5","7","97","4789","180212735666229437"],["2","2","2","2","2","2","2"]],["17580100174820517402163427",["2","31","283550002819685764551023"],["2","2","2"]],["17580100174820517402163453",["2","2","3","7","7","7","2017","11049767","191640352373"],["2","2","2","2","2","2"]],["17580100174820517402163481",["2","2","2","5","7","11","17","41","593","15889","354463","2451973"],["3","2","2","2","2","2","2","2","2","2"]],["17580100174820517402163493",["2","2","7471193","588262817424891761"],["2","2","2"]],["17580100174820517402163541",["2","2","5","71","1295688217","9555039610111"],["2","3","2","2","2"]]];
for(const [s,F,W] of DATA){
 const n=BigInt(s),f=F.map(BigInt),w=W.map(BigInt);
 if(f.reduce((a,b)=>a*b,1n)!==n-1n||!f.every(proven))throw Error('factorization');
 const distinct=[...new Set(f)];
 if(distinct.length!==w.length)throw Error('witness count');
 distinct.forEach((q,i)=>{
  const a=w[i];
  if(modpow(a,n-1n,n)!==1n||
     gcd(modpow(a,(n-1n)/q,n)-1n+n,n)!==1n)throw Error('Pocklington');
 });
}
const banks=[[[19,4],[3,1],[31,14],[17,10],[7,5],[13,9],[29,1],[5,1],[37,20],[41,2],[23,15],[11,6],[43,24]],[[11,2],[3,1],[31,29],[43,11],[7,2],[5,3],[17,15],[47,12],[29,21],[19,7],[23,16],[37,5],[13,4],[41,20],[53,36]]];
for (const [t,a,n] of [[0,3,10631982430090714327513n],[1,6,17580100174820517402163399n]]){
 let m=[0];for(const b of [0,2,7,8,0,18])m.push(m.at(-1)+a+b);
 const starts=m.map(h=>n+2n*BigInt(h));
 if(t===0 ? !starts.every(proven) : starts.join()!==DATA.map(row=>row[0]).join())throw Error('endpoint');
 if(n%2n!==1n||!banks[t].every(([p,r])=>(n+2n*BigInt(r))%BigInt(p)===0n))throw Error('CRT');
 for(let j=1;j<m.at(-1);j++)if(!m.includes(j)&&
  !banks[t].some(([p,r])=>j%p===r))throw Error('uncovered interior');
}

```

## Exact cap lower bounds

At each search state record the remaining interior half-offsets and the available primes. Pick a missing offset with the fewest possible primes. A covering assignment must clear that offset with some available prime p, and doing so forces the residue at p. Branch on those choices. A state is impossible when the sum over remaining primes of their individual maximum coverage falls short; this bound ignores overlaps, so it cannot discard a feasible state. Memoization merges states with identical remaining offsets and primes. The exact failures at 41 and 47 respectively exclude all lower caps; the separate witnesses attain 43 and 53. The following replay uses three 32-bit words for the uncovered set and a bitmask for the primes. The large failed search may take a minute.

```js
function run(a,cap,skip=0){
const isPrime=n=>n>1&&Array.from({length:Math.floor(Math.sqrt(n))-1},(_,i)=>i+2).every(i=>n%i);
let m=[0];for(const b of [0,2,7,8,0,18])m.push(m.at(-1)+a+b);
const out=Array.from({length:m.at(-1)},(_,i)=>i).filter(i=>!m.includes(i)), N=out.length;
const P=Array.from({length:cap-2},(_,i)=>i+3).filter(p=>p!==skip&&isPrime(p));
const rows=P.map((p,j)=>Array.from({length:p},(_,r)=>{
if(m.some(x=>x%p===r))return null;
let b=[0,0,0];out.forEach((x,i)=>{if(x%p===r)b[i>>>5]|=1<<(i&31)});
return b.some(Boolean)?{j,r,b}:null}));
const pool=rows.map(xs=>xs.filter(Boolean));
const opt=out.map(x=>P.map((p,j)=>rows[j][x%p]).filter(Boolean));
const pop=(a)=>{a-=a>>>1&0x55555555;a=(a&0x33333333)+(a>>>2&0x33333333);a=a+(a>>>4)&0x0f0f0f0f;return Math.imul(a,0x01010101)>>>24};
const hit=([a,b,c],x,y,z)=>pop(a&x)+pop(b&y)+pop(c&z);
const memo=new Set();let visits=0;
function go(x,y,z,A,n){
 if(!n)return []; if(!A)return null;
 visits++;
 const key=(BigInt(x>>>0)<<48n)|(BigInt(y>>>0)<<16n)|(BigInt(z) << 80n)|BigInt(A);
 if(memo.has(key))return null;
 let pot=0;for(let B=A;B;B&=B-1){const j=31-Math.clz32(B&-B);let k=0;for(const o of pool[j])k=Math.max(k,hit(o.b,x,y,z));pot+=k;}
 if(pot<n){memo.add(key);return null;}
 let best=null;
 for(let k=0;k<3;k++)for(let B=[x,y,z][k];B;B&=B-1){
  const i=32*k+31-Math.clz32(B&-B);const o=opt[i].filter(e=>A&(1<<e.j));
  if(!o.length){memo.add(key);return null;}
  if(!best||o.length<best.length)best=o;
  if(best.length===1)break;
 }
 const order=best.map(o=>[o,hit(o.b,x,y,z)]).sort((a,b)=>b[1]-a[1]);
 for(const [{b,j,r},k] of order){
  const s=go(x&~b[0],y&~b[1],z&~b[2],A^(1<<j),n-k);
  if(s)return [[P[j],r],...s];
 }
 memo.add(key);return null;
}
const full=Array.from({length:3},(_,j)=>N-32*j>=32?-1:N-32*j>0?(1<<(N-32*j))-1:0);
return [a,cap,go(...full,(1<<P.length)-1,N),visits];
}
for(const [a,cap] of [[3,41],[6,47]]){
 const result=run(a,cap);
 if(result[2]!==null)throw Error('cutoff');
 console.log(result);
}
```

The old finite scan's sixth-gap failure is therefore not a global no-go even for *consecutive* realizations of these six-gap prefixes. To use the observation on Gilbreath itself still requires controlling the rest of the packet and its interaction with the left wall at the prime 2.
