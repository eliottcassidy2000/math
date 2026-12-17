# The two shortest same-line modular alias hulls have no prime start through 10^16

Apply [Euler's sharp joint-hull census](https://github.com/eliottcassidy2000/math/blob/4389800eed7d85e0e98c65122b44a5f0b56ecfa6/research/gilbreath-modular-alias-sharp-two-window-hulls.md) to its unique width-13 (mod 5) and width-15 (mod 15) shortest placements. The hulls have lengths 722 and 1220. **Neither placement has all required sites prime for any positive start at most 10^16**, before asking whether unintended interior primes occur. This does not exclude larger starts or longer hulls.

| Hull | Legal classes modulo 31# | Starts screened after 31# | Last prime used to remove a start in sieve through 1000 | Survivors |
|---:|---:|---:|---:|---:|
| 722 | 1,600 | 79,776,454 | 797 | 1 |
| 1220 | 504 | 25,129,571 | 409 | 0 |

The lone survivor on the first line is 768,803,923,863,887. At offset 90 the required site is composite:
     
    768803923863887 + 90 = 1039 × 739946028743.

The same candidate also fails at 13 other required sites by factors up through 200000. A sieve survivor is not even a near hit by number of required primes. No probable-prime test is needed for the exclusion.

The code counts all legal starts above 31; at starts up to 1000 a wheel prime might itself be a required site. Therefore check those starts separately by trial division, even if they were previously excluded by a wheel. All calculations of n=c+(31#)j beyond the machine integer range are with BigInt. Sieve tests use j modulo small primes after transporting each obstruction to the progression coordinate.

## Choosing a better target if minimum span is not mandatory

Among the 18 admissible four-gram hulls of length at most 800, the best through-31 survival count is 10,800, on hull 782: loop value 61, tail 16, reversed orientation, shift 510. This is 6.75 times the through-31 count at minimum length. Among the 14 five-gram hulls at most 1300, the best has 2,520 classes on hull 1292: loop value 182, tail 28, reversed, shift 690. This is exactly five times the minimum-length count. This is a priority rule using **only** the required sites; it needs a separate interior-composite test and is not a density claim about primes. The same-length census in Euler's source can reproduce the rankings by multiplying p minus the number of occupied translated residues independently at primes through 31.

## Exact finite exclusion replay

```js
const T=[[0,2,6,14,30,62,66,74,90,212,216,224,240,242,480,482,486,494,510,632,636,644,660,692,696,704,720,722],[0,2,6,14,30,62,156,164,180,212,216,224,240,272,276,290,930,932,936,944,960,992,996,1004,1020,1052,1146,1154,1170,1202,1206,1220]];

function primes(N){const a=new Uint8Array(N+1),p=[];for(let i=2;i<=N;i++)if(!a[i]){p.push(i);for(let j=i*i;j<=N;j+=i)a[j]=1;}return p;}
function run(T,L){
 const P=primes(1000);const S=p=>{const f=new Uint8Array(p);for(let t of T)f[(p-t%p)%p]=1;return f;};
 let C=[0],M=1;
 for(const p of P.filter(x=>x<=31)){const G=[],f=S(p);for(const c of C)for(let j=0;j<p;j++){let x=c+M*j;if(!f[x%p])G.push(x);}M*=p;C=G;}
 const p2=P.filter(x=>x>31), inv=p2.map(p=>{const z=M%p;for(let j=1;j<p;j++)if(z*j%p===1)return j;});
 const base=p2.map((p,i)=>T.map(t=>((p-t%p)%p)*inv[i]%p));const freq=Array(p2.length).fill(0);let tested=0,left=[];
 for(const c of C){
  const pts=p2.map((p,i)=>{const f=new Uint8Array(p);for(let b of base[i])f[(b+p-c%p*inv[i]%p)%p]=1;return f;});
  const N=Number((L-BigInt(c))/BigInt(M));
  for(let j=0;j<=N;j++){
    if(j===0&&c<=31)continue;tested++;let k=0;while(k<p2.length&&!pts[k][j%p2[k]])k++;if(k<p2.length)freq[k]++;
    else left.push(BigInt(c)+BigInt(M)*BigInt(j));
  }
 }
 return {phases:C.length,tested,max:p2[freq.findLastIndex(x=>x>0)],left:left.map(String)};
}
const L=10000000000000000n;
const Z=T.map(t=>run(t,L));
const want=[{phases:1600,tested:79776454,max:797,left:["768803923863887"]},{phases:504,tested:25129571,max:409,left:[]}];
if(JSON.stringify(Z)!==JSON.stringify(want))throw Error("sieve totals");
if(BigInt(Z[0].left[0])+90n!==1039n*739946028743n)throw Error("composite certificate");
function smallPrime(n){if(n<2)return false;for(let j=2;j*j<=n;j++)if(n%j===0)return false;return true;}
for(const t of T)for(let n=1;n<=1000;n++)if(t.every(x=>smallPrime(n+x)))throw Error("small start");
```

Archive draws: [mandatory Schläfli board coverage](https://github.com/eliottcassidy2000/math/commit/a002004e161acf040918b01521e92b00f5f93efb) suggested separating every required site from merely allowed sites; [Fibonacci–divisor determinant clock](https://github.com/eliottcassidy2000/math/commit/020dcabbc1ec278a8722ebf1c97ee6c49008bfe0) suggested transferring the modulus to the progression coordinate rather than reading an actual large integer; [joint shadow surplus](https://github.com/eliottcassidy2000/math/commit/23701cc2fe947ab11f8b168e3f2cea5a05d07edb) suggested screening the translated union before inspecting the two windows separately.

## Follow-through: both denser placements also excluded up to 10^15

The same exact required-site sieve gives no survivor for either suggested target through starts of 10^15. Hull 782 had 53,849,090 wheel survivors through 31 and needs no additional prime beyond 659. Hull 1292 had 12,564,790 wheel survivors through 31 and needs no additional prime beyond 523. Test starts at most 1000 separately as before. Larger spans and starts remain open.

Append to the preceding replay:
```js
const T2=[[0,2,6,14,30,152,156,164,180,212,216,224,240,272,510,512,516,524,540,572,576,584,600,722,726,734,750,782],[0,2,6,14,30,62,66,74,90,122,486,494,510,542,546,602,690,692,696,704,720,752,1116,1124,1140,1172,1176,1184,1200,1232,1236,1292]];
const Z2=T2.map(t=>run(t,1000000000000000n));
if(JSON.stringify(Z2)!==JSON.stringify([{"phases":10800,"tested":53849090,"max":659,"left":[]},{"phases":2520,"tested":12564790,"max":523,"left":[]}]))throw Error("denser census");
for(const t of T2)for(let n=1;n<=1000;n++)if(t.every(x=>smallPrime(n+x)))throw Error("small denser start");
```
