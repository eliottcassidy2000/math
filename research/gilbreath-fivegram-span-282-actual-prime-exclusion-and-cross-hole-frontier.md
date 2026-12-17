# Span 282: finite prime exclusion and the exact four-guard cross-hole frontier

Take [Littlewood's shortest shared-wheel mod-15 five-gram alias](https://github.com/eliottcassidy2000/math/blob/66b63e10576832959839238072c996e49ba5247d/research/littlewood-gilbreath-sharp-fivegram-full-modulus-collisions.md), with half-gap parameters (x,z)=(47,3). A has first local failure at depth 5, B at depth 6. Their physical prime offsets are
```
A: 0 2 6 14 30 62 156 164 180 212 216 224 240 272 276 282
B: 0 2 6 14 30 62 66 74 90 122 216 224 240 272 276 282
```
Fix a common start residue modulo M=19#=9,699,690, but otherwise allow the two actual starts to vary independently. There are exactly 12 common residues. **Neither tape occurs in any of them with whole window below 100 trillion.** In fact neither passes even the required-primes test in these classes. Allow separate phases at 23 and 29, then sieve the 16 required sites through 499. This gives:

| Tape | Start classes mod 29# | Starts before the cheap sieve | After sieve | All sites pass strong base 2 |
|---|---:|---:|---:|---:|
| A | 1,920 | 29,676,837 | 2,135 | 0 |
| B | 1,920 | 29,676,833 | 2,160 | 0 |

All integers in these Number operations are smaller than 2^53. The strong base-2 test uses BigInt; only rejection is used, so no pseudoprime assumption is needed. Starts at most 500 are checked directly by trial division. The result excludes these marked windows, not other five-gram aliases. At a common legal phase, both tapes have the same number of guarded holes, for any set of common guarding primes: both use the same physical span and none of the required offsets is hit. Neither side's four cross-holes can be hit by these common guard primes, though.

## Exactly four split guards targeting all eight cross-holes

Let B start minus A start be mM. A's holes that are required by B are {66,74,90,122}; B's are {156,164,180,212}. Above 19 no prime can hit two on one side (all within-side differences have prime divisors at most 7). Therefore with four guards each prime must cover one named hole on each side. For a match (a,b), prime p must satisfy p | (mM + b - a), and it is legal exactly when no required A offset is a mod p and no required B offset is b mod p. These tests also suffice: CRT chooses A's start with the four specified residues and any one of the 12 common base phases; B is then pinned by mM. This covers only the eight cross-holes, not all other holes, and does not certify the survivors prime.

The full Pareto frontier (largest guard prime, signed m of a witness at minimum absolute separation for that cap) is:
```
(37,224) (59,-151) (71,110) (113,-32) (131,26) (163,-2) (859,1).
```
For example at cap 37 the four triples (p,A hole,B hole) are (23,66,156), (31,74,180), (29,90,164), (37,122,212). Cap 163 permits a B-first separation of 19,399,380. At the nearest separation M the exact cap is 859 A-first, or 7393 B-first. No cap below 37 works, even at unlimited separation.

To certify the full frontier, enumerate the 4! matchings and distinct legal primes at most 131. Each choice fixes a congruence on m modulo the product of four primes. Its least signed absolute representative gives the minimum separation for those guards, so no search limit on m is used. For a smaller separation than the winning 26M, factor the 16 possible differences for each orientation of each |m|≤25. Only |m|=1 or 2 improves the frontier. In particular the minimum over 3≤|m|≤25 is 193, already dominated by the separation 2M at cap 163.

## What transfers

- [Common-wheel switch cubes](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/common-wheel-switch-cubes-and-three-way-sieve-coupling.md): joint phase legality is a union condition; it sharply cuts the scan without forcing later phases to agree.
- [CRT guard pinning](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/dickson-consecutive-prime-packet-crt-guards.md): coverage of unwanted slots and primality of wanted slots are separate tests.
- [Dyadic two-spike rigidity](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/dyadic-two-spike-rigidity-and-prime-wheel-decoding.md): the bounded two-spike model keeps height information. The marked swap here is not within that height promise; the actual-prime test reads the physically shifted four-offset block instead. Together they distinguish bounded fold repair from legality of its inputs.

## Exact JavaScript replay

```js
const shortCheck=(()=>{const M=9699690, X=[0,2,6,14,30,62,156,164,180,212,216,224,240,272,276,282],
Y=[0,2,6,14,30,62,66,74,90,122,216,224,240,272,276,282],
GA=[66,74,90,122], GB=[156,164,180,212];
function mod(n,p){return (n%p+p)%p}
function allowed(p){const R=[];for(let i=0;i<4;i++)if(X.every(x=>mod(x-GA[i],p)))for(let j=0;j<4;j++)if(Y.every(y=>mod(y-GB[j],p)))R.push([i,j,mod(GA[i]-GB[j],p)]);return R;}
function best(delta,primes){const dp=new Map([[0,[]]]);for(let p of primes){let R=allowed(p).filter(e=>mod(delta,p)===e[2]);if(!R.length)continue;let add=[];for(let [state,receipt] of dp)for(let [i,j] of R){let b=(1<<i)|(1<<(4+j));if(!(b&state)&&!dp.has(b|state))add.push([b|state,[...receipt,[p,GA[i],GB[j]]]]);}for(let [z,r] of add)dp.set(z,r);if(dp.has(255))return dp.get(255);}return null;}
function factors(n){const ps=[];n=Math.abs(n);for(let d=2;d*d<=n;d++)if(n%d===0){ps.push(d);while(n%d===0)n/=d;}if(n>1)ps.push(n);return ps;}
const fact=d=>[...new Set(GA.flatMap(i=>GB.flatMap(j=>factors(d+j-i))))].filter(p=>p>19).sort((a,b)=>a-b);

const ps=Array.from({length:113},(_,i)=>i+19).filter(p=>p>19&&factors(p).length===1&&factors(p)[0]===p);
function inv(a,p){for(let b=1;b<p;b++)if(a*b%p===1)return b;throw Error("no inverse");}
const E=Array.from({length:4},()=>Array.from({length:4},()=>[]));
for(let p of ps){const m=inv(M%p,p),iv=Array.from({length:p},(_,i)=>i?inv(i,p):0);for(let [i,j,r] of allowed(p))E[i][j].push([p,m*r%p,iv]);}
const R=new Map();
function dfs(i,J,L,z,w,C){if(i===4){const m=z<=w-z?z:z-w;if(!m)throw Error("zero");if(!R.has(C)||Math.abs(m)<Math.abs(R.get(C)[0]))R.set(C,[m,L]);return;}
for(let j=0;j<4;j++)if(!(J>>j&1))for(let [p,r,v] of E[i][j])if(w%p){const a=z+w*mod((r-z%p)*v[w%p],p);dfs(i+1,J|1<<j,[...L,[p,GA[i],GB[j]]],a,w*p,Math.max(C,p));}}
dfs(0,0,[],0,1,0);
let m=Infinity,P=[];for(let p of ps)if(R.has(p)&&Math.abs(R.get(p)[0])<m){P.push([p,...R.get(p)]);m=Math.abs(R.get(p)[0]);}
const short=[];for(let m=1;m<26;m++){
 const r=[1,-1].map(sign=>best(sign*m*M,fact(sign*m*M))?.at(-1)[0]??Infinity);
 short.push(Math.min(...r));}
return [P.map(([p,m])=>[p,m]),short[0],short[1],Math.min(...short.slice(2))];})();
if(JSON.stringify(shortCheck)!==JSON.stringify([[[37,224],[59,-151],[71,110],[113,-32],[131,26]],859,163,193]))throw Error(JSON.stringify(shortCheck));
const scan = (()=>{const A=[0,2,6,14,30,62,156,164,180,212,216,224,240,272,276,282];
const B=[0,2,6,14,30,62,66,74,90,122,216,224,240,272,276,282];
const top=10**14,allp=Array.from({length:500},(_,i)=>i+2).filter(p=>{for(let d=2;d*d<=p;d++)if(p%d===0)return false;return true});
function pass(n){let N=BigInt(n),d=N-1n,e=0;while(!(d&1n)){d>>=1n;e++}let a=2n,t=1n;for(;d;d>>=1n,a=a*a%N)if(d&1n)t=t*a%N;if(t===1n||t===N-1n)return true;while(--e>0){t=t*t%N;if(t===N-1n)return true;}return false;}
function trial(n){if(n<2)return false;for(let d=2;d*d<=n;d++)if(n%d===0)return false;return true;}
for(let n=2;n<=500;n++)if([A,B].some(T=>T.every(h=>trial(n+h))))throw Error("small witness");
let report=[];
for(const T of [A,B]){
 let P=[0],w=1;const U=[...new Set([...A,...B])];
 for(let p of allp.filter(p=>p<=29)){const S=p<=19?U:T;const allowed=new Set(Array.from({length:p},(_,i)=>i).filter(i=>S.every(h=>(i+h)%p)));const Q=[];for(let a of P)for(let b=a;b<a+w*p;b+=w)if(allowed.has(b%p))Q.push(b);P=Q;w*=p;}
 let cases=0,passed=0,H=[];
 const tests=allp.filter(p=>p>29).map(p=>{let b=new Uint8Array(p);for(let h of T)b[(p-h%p)%p]=1;return [p,b]});
 for(let a of P)for(let n=a;n<=top-282;n+=w){cases++;if(n<=500||tests.some(([p,b])=>b[n%p]))continue;passed++;if(T.every(h=>pass(n+h)))H.push(n);}
 report.push([P.length,w,cases,passed,H]);
}
return report;})();
if(JSON.stringify(scan)!==JSON.stringify([[1920,6469693230,29676837,2135,[]],[1920,6469693230,29676833,2160,[]]]))throw Error(JSON.stringify(scan));
```
