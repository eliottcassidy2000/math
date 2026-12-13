# 67,607 would need over sixteen million primes in a finite cover

**Finite-cover obstruction only.** The certified signed-exponent prime P=2^16389+67607 forces both **3,472,967** and **13,067,773** into its doubling order. The [CRT-digit lemma](https://github.com/eliottcassidy2000/math/commit/21b262a0053e41e80279020b25b5c207f1c2d7af) now proves a lower bound of **16,542,653 distinct covering primes** for 67,607, not 1,915. Any such period is at least **67,400,805,697,986,722,448,701,760**. This does not prove existence of a positive-exponent prime or rule out a smaller Sierpiński number.

## Forced rows and size

The primality of P is the published ECPP input from [Helm, Moore and Samidoost](https://www.kurims.kyoto-u.ac.jp/EMIS/journals/INTEGERS/papers/i61/i61.pdf#page=4). This is the prime at negative exponent −16389, so a finite prime cover (whose rows are periodic) must include P. To find factors I sieved small primes and directly checked divisibility of 2^16389+67606; the proof uses only the two factors stated, not exhaustion of that sieve.

For ℓ=3,1913,3472967,13067773, exact division gives v_ℓ(P−1)=1. Direct modular exponentiation gives 2^((P−1)/ℓ)≠1 modulo P in all four cases. Thus all four divide ord_P(2). The digit-probe bound gives
```
1 + (3−1) + (1913−1) + (3472967−1) + (13067773−1) = 16542653.
```
The last two digit families alone require 16,540,739 distinct primes greater than 6,945,934, including P. The 13,067,773-coordinate requires that many distinct odd primes congruent to 1 modulo 13,067,773, so some covering prime is at least 341,533,382,359,059. Those requirements apply to every finite cover, not just a fixed wheel.

## Independent factors in the cover period

Start from the [signed menu at −53, −37, 27](https://github.com/eliottcassidy2000/math/commit/2ee8db5170d084cfca1331b311eed027f2cc505d), whose possible doubling-order LCMs have numerical minimum 1,485,120. None of the eight possible primes in these menus has p−1 divisible by either new factor, so their respective orders are coprime to the two new factors. This alone gives
```
L ≥ 1,485,120 × 3,472,967 × 13,067,773 = 67,400,603,496,176,233,920.
```
One more factor is independent. For the positive witness N=67607·2^531+1 used in the [joint period-support test](https://github.com/eliottcassidy2000/math/commit/bd1a6d4e4acf99a843b6d831ffb142f7b95e6c1b), augment the smooth bank by the two newly forced primes. Put in the bank every prime through one million, both new primes, and every factor of q−1 for the eight signed-menu choices (the latter are a superset of the factors of their doubling orders). Let E be the product of the largest powers of each bank prime that are strictly below N. The exact replay obtains gcd(N,2^E−1)=1. Thus whichever prime Q covers N, ord_Q(2) has a prime factor outside this augmented bank: otherwise ord_Q(2)≤Q−1<N would divide E. That distinct factor is at least 1,000,003. Multiplying gives the headline lower bound. No factoring of the 531-exponent witness is assumed.

## Replay (Node.js)

The modular gcd step uses repeated powering by prime powers to avoid storing E. It takes longer than the exact order tests. The only external primality input is the published certificate for P.

```js
function primeFactors(n){
 const L=[];for(let d=2n;d*d<=n;d+=d===2n?1n:2n)
   while(n%d===0n){L.push(d);n/=d;}
 if(n>1n)L.push(n);return L;
}
function pow(x,e,n){let z=1n;for(;e;e>>=1n,x=x*x%n)if(e&1n)z=z*x%n;return z;}
function gcd(a,b){for(;b;){const t=a%b;a=b;b=t;}return a<0n?-a:a;}
const P=(1n<<16389n)+67607n,U=P-1n;
const F=[3n,1913n,3472967n,13067773n];
for(const l of F)if(primeFactors(l).join()!==String(l)||
    U%l!==0n||U%(l*l)===0n||pow(2n,U/l,P)===1n)throw Error("order");
const menu=[[13n,461n,1108501n,1355843n],[31n,4433516809n],[198017n,45824641n]];
const signed=[(1n<<53n)+67607n,(1n<<37n)+67607n,(67607n<<27n)+1n];
const bounds=menu.map((L,j)=>{
 if(L.reduce((a,b)=>a*b,1n)!==signed[j])throw Error("menu factors");
 return L.map(p=>{
  if(primeFactors(p).join()!==String(p)||(p-1n)%F[2]===0n||(p-1n)%F[3]===0n)
    throw Error("menu prime");
  let o=p-1n;
  for(const q of new Set(primeFactors(o)))while(o%q===0n&&pow(2n,o/q,p)===1n)o/=q;
  return o;
 });
});
const lcm=(a,b)=>a/gcd(a,b)*b;
let base=null;
for(const a of bounds[0])for(const b of bounds[1])for(const c of bounds[2]){
 const t=lcm(lcm(a,b),c);if(base===null||t<base)base=t;
}
if(base!==1485120n||[1000001n,1000002n].some(p=>primeFactors(p).join()===String(p))||
    primeFactors(1000003n).join()!=="1000003")throw Error("base");
const B=1000000,N=(67607n<<531n)+1n,pr=new Uint8Array(B+1).fill(1);
pr[0]=pr[1]=0;for(let i=2;i*i<=B;i++)if(pr[i])for(let j=i*i;j<=B;j+=i)pr[j]=0;
const bank=new Set([...F,...menu.flat().flatMap(q=>primeFactors(q-1n))]);
for(let i=2;i<=B;i++)if(pr[i])bank.add(BigInt(i));
let z=2n;
for(const l of bank){let t=l;while(t*l<N)t*=l;z=pow(z,t,N);}
if(gcd(z-1n,N)!==1n)throw Error("augmented support");
const rows=1n+F.reduce((r,l)=>r+l-1n,0n), L=base*F[2]*F[3]*1000003n;
if(rows!==16542653n||L!==67400805697986722448701760n)throw Error("bounds");
console.log(String(rows),String(L));
```
