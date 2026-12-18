# The 182-halving norm has exactly two candidate ideals up to conjugation

**PROVED** factorization, primality, and complete ideal target list for the unpinned integral norm problem. Principality and the pins are not decided. Continue the [182 ramification and positive-sign test](https://github.com/eliottcassidy2000/math/blob/2c958454844e824fbe57d46f03d39233c1f077a9/research/erdos-collatz-182-ramified-163-Heegner-local-comparison.md), which forces the positive norm sign whenever a target is principal.

For C=2^182, D=(C+3)/7, the squarefree norm factors as
```
N=(47C+253)/63 = 5003 · 914083809025020243001403098154625086917128944761769.
```
Both rational primes split. Keeping one fixed root of D at the large prime and varying the ±704 root at 5003, the only targets up to conjugation are (N, sqrt(D)−r) with
```
3716985759021911343778125175106486258790955007071357781
3557021092442532801252879632929426868580457441738048206
```
These are two distinct invertible ideals in the maximal order, not merely two congruences in an assumed maximal presentation Z[sqrt(D)]. The radicand need not yet be fully factored for this step: since neither prime divides D, neither divides any square factor removed from D or the index of that order. The split prime ideals are therefore exactly the ones selected by the two roots of sqrt(D) modulo each prime. Squarefree norm demands one side at each prime, and simultaneous conjugation halves the four choices. Any solution of the marked norm equation has to generate one of these ideals or its conjugate.

## Standalone exact arithmetic verification

Trial division proves the two small base primalities; each of the three larger primes uses the single displayed prime factor q of n−1 and Pocklington's criterion with base 2. In every row q²>n, so one does not need a complete factorization of n−1. CRT checking the displayed roots then completes the ideal classification. This certificate uses no probability or GRH.

```js
function trial(n){
 if(n<2n)return false;
 if(n%2n===0n)return n===2n;
 for(let i=3n;i*i<=n;i+=2n)if(n%i===0n)return false;
 return true;
}
function pow(a,b,n){let s=1n;for(;b;b>>=1n,a=a*a%n)if(b&1n)s=s*a%n;return s;}
function gcd(a,b){while(b)[a,b]=[b,a%b];return a<0n?-a:a;}
const P=855026742915491n,A=82705452740882090501817518371n,
 B=2770824165873548763857103748316515165134251233n,
 Q=914083809025020243001403098154625086917128944761769n;
if(!trial(P)||!trial(5003n))throw Error("trial division");
for(const [n,q] of [[A,P],[B,A],[Q,B]]){
 if((n-1n)%q||q*q<=n||pow(2n,n-1n,n)!==1n||gcd(pow(2n,(n-1n)/q,n)-1n,n)!==1n)throw Error("Pocklington");
}
const C=1n<<182n,D=(C+3n)/7n,N=(47n*C+253n)/63n;
const r=[3716985759021911343778125175106486258790955007071357781n,
 3557021092442532801252879632929426868580457441738048206n];
if(N!==5003n*Q||gcd(D,N)!==1n||r.some(x=>(x*x-D)%N))throw Error("norm and roots");
if(r[0]%5003n!==704n||r[1]%5003n!==4299n||r[0]%Q!==r[1]%Q||r[0]%Q===0n)throw Error("two conjugacy classes");
```
