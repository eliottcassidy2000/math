# Finite Sierpiński covers: a forced prime costs one row per alternate CRT digit

**PROVED about finite covering certificates, not about minimality.** A negative-exponent prime imposes a lower bound on the number of distinct primes in *any* finite cover. Applied to the five candidates below 78,557, the bounds are **9,587,745; 1,794; 549; 2,130; 1,915**. No smaller candidate is eliminated by this result. The [PrimeGrid search](https://www.primegrid.com/forum_thread.php?id=972) still tracks 21,181; 22,699; 24,737; 55,459; and 67,607. One prime k·2^n+1 with positive n for each would settle the minimum.

## 1. The signed exponent and its single-coordinate neighbors

A finite prime cover consists of distinct odd primes whose divisibility classes cover every positive exponent n of k·2^n+1. A usable prime q has exactly one residue class modulo d_q=ord_q(2). Take L=lcm_q d_q. The same classes cover every integer n by periodicity, and use inverses of 2 at negative exponents. In particular divisors at n=−r are precisely the odd prime divisors of k+2^r.

If k+2^r=P is prime, P is forced into every cover. Put n₀=−r and d=ord_P(2). Write each CRT coordinate of n₀ mod L in base ℓ for the prime ℓ of that coordinate. For each ℓ^a∥d and each of its a lowest digit positions, form the ℓ−1 probe residues obtained by replacing that digit by one of its other values, leaving **all** other digits in every coordinate unchanged.

Every probe leaves P's class. A prime covering a probe with changed digit j (starting at 1) must have v_ℓ(d_q)≥j; otherwise it would divide at n₀ as well, contrary to the uniqueness of P. A row covering probes at two different prime coordinates would see its changed digit restored at the other probe, impossible. Within one coordinate, a row serving the probe at the larger position distinguishes it from any change at a lower position, and alternatives at the same position differ. Thus every probe needs a distinct prime, separate from P. This proves
```
|cover| ≥ 1 + Σ_{ℓ^a∥d} a(ℓ−1).
```
In particular, for a single highest digit at ℓ^a, together with P this requires ℓ distinct primes congruent to 1 modulo ℓ^a. If ℓ is odd, such primes are actually 1 modulo 2ℓ^a, so the largest is at least 2ℓ^(a+1)+1.

## 2. Exact application

| k | r | Mandatory P=k+2^r | Order, or verified divisor of order | Minimum cover size |
|---:|---:|---:|---:|---:|
| 21,181 | 28 | 268,456,637 | 2²·7·9,587,737 | 9,587,745 |
| 22,699 | 26 | 67,131,563 | 2·83·283·1429 | 1,794 |
| 24,737 | 17 | 155,809 | 2⁴·3²·541 | 549 |
| 55,459 | 14 | 71,843 | 2·17·2113 | 2,130 |
| 67,607 | 16,389 | 2^16389+67607 | at least the divisor 3·1913 | 1,915 |

The first four primes and orders admit the short exact replay below. For the fifth, the primality input is the certified number of [Helm, Moore and Samidoost, *Resolution of the Mixed Sierpiński Problem*, p. 4](https://www.kurims.kyoto-u.ac.jp/EMIS/journals/INTEGERS/papers/i61/i61.pdf#page=4); see also [the listed certificate](https://factordb.com/cert.php?id=1100000000537223829). The primality is not re-proved by this code: it independently checks that neither 2^((P−1)/3) nor 2^((P−1)/1913) equals 1 modulo P. The mixed problem is not the ordinary one. For 21,181 the largest cover prime would have to be at least **183,849,401,562,339**.

## 3. Control: 78,557 really is a period-36 cover, and no cover has smaller period

The Selfridge rows (p; exponent class) are (3;0 mod 2), (5;1 mod 4), (7;1 mod 3), (13;11 mod 12), (19;15 mod 18), (37;27 mod 36), (73;3 mod 9). They cover all residues modulo 36, and every listed divisor is smaller than all positive-exponent terms. The only other possible prime with order dividing 36 is 109: it covers residue 31 modulo 36, already covered by 7. Each Selfridge prime has a private residue among **all** these primes: respectively 0, 5, 7, 11, 15, 27, 3. Thus this is the unique inclusion-minimal cover within period dividing 36.

Every cover period must support both signed exponents −31 and −33. The respective possible orders are {4,35,356,5658} and {9,117671412}, obtained by factoring 78557+2^31 and 78557+2^33. The smallest least common multiple of one order from each bank is 36. This proves a global minimum on the cover period, not a minimum on the integer k.

The fold from the full exponent cycle to individual CRT digits is the key distinction from [negative-exponent covering-period obstructions](https://github.com/eliottcassidy2000/math/commit/2ee8db5170d084cfca1331b311eed027f2cc505d) and [pairwise packing of distinct signed exponents](https://github.com/eliottcassidy2000/math/commit/fa05b585edcf12c02f2e474cc8c1466245391cee): we extract many mandatory rows from one isolated divisor. The method imposes no bound on how many primes may occur in an unrestricted finite cover. Nor does it assume that every Sierpiński number has a finite prime cover.

## Exact replay (Node.js)

```js
function factor(n){
 const q=[];for(let j=2;j*j<=n;j+=j===2?1:2){let e=0;while(n%j===0){n/=j;e++;}if(e)q.push([j,e]);}
 if(n>1)q.push([n,1]);return q;
}
function mp(x,e,p){let y=1n;for(;e;e>>=1n,x=x*x%p)if(e&1n)y=y*x%p;return y;}
function order(p){
 let d=p-1;for(const [r] of factor(d))while(d%r===0&&mp(2n,BigInt(d/r),BigInt(p))===1n)d/=r;
 return d;
}
const seeds=[[21181,28],[22699,26],[24737,17],[55459,14]];
const check=seeds.map(([k,r])=>{
 const p=k+2**r;if(factor(p).length!==1||factor(p)[0][0]!==p)throw Error("not prime");
 const d=order(p),f=factor(d),rows=1+f.reduce((n,[l,a])=>n+a*(l-1),0);
 return {k,r,p,d,f,rows};
});
const P=(1n<<16389n)+67607n;
for(const p of [3n,1913n])if((P-1n)%p||mp(2n,(P-1n)/p,P)===1n)throw Error("order");
const partial=1+(3-1)+(1913-1);

if(check.map(x=>x.rows).join()!=="9587745,1794,549,2130"||partial!==1915)throw Error("bounds");
const bank=factor(2**36-1).map(x=>x[0]),privateAt=[0,5,7,11,15,27,3];
const original=[3,5,7,13,19,37,73], hits=(p,n)=>(78557n*mp(2n,BigInt(n),BigInt(p))+1n)%BigInt(p)===0n;
if(bank.join()!=="3,5,7,13,19,37,73,109"||
   !Array.from({length:36},(_,i)=>i).every(i=>original.some(p=>hits(p,i)))||
   !privateAt.every((i,j)=>bank.filter(p=>hits(p,i)).join()===String(original[j])))
  throw Error("period 36");
const b=[31,33].map(r=>factor(78557+2**r).map(([p])=>order(p)));
const gcd=(a,b)=>b?gcd(b,a%b):a;
if(b[0].join()!=="4,35,356,5658"||b[1].join()!=="9,117671412"||
   Math.min(...b[0].flatMap(d=>b[1].map(e=>(d/gcd(d,e))*e)))!==36)
  throw Error("period lower bound");
console.log(check,partial,b);
```
