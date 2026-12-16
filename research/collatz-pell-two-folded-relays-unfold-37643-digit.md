# Two folding prime reads recover the live 37643 digit

The [single-prime relay at 3162011](https://github.com/eliottcassidy2000/math/blob/ed2bca288b2be22e970054c29a30d5e37f955153/research/collatz-pell-relays-37643-3162011-reflection-test.md) is sharp for one prime. But the two earlier folding primes **225859 and 752861 together** recover the digit with no extra phase mark, even though each misses it on some coarse cells. The largest prime required by a uniform two-read bank drops from 3162011 to **752861**, and this new bound is sharp for raw seed reads.

Let P=37643, z₀=6+√6, U=5+2√6, and ρ=z̄₀/z₀. At good p the raw B is a unit-affine function of the square of the first coordinate of z₀U^e. If two exponent digits e,e' give the same raw read, either they already agree mod P (the sign case) or U^(e+e')=±ρ (the reflection case). In the latter case, the two signs give the same required exponent sum mod P: −1, if present in the unit subgroup, has even order two, hence exponent divisible by the odd factor P.

The exact computations in the norm-one groups are:

| Prime | ord(U) | d such that U^d=ρ | e+e' mod P for any collision of distinct digits |
|---:|---:|---:|---:|
| 225859 | 75286 | 67822 | 30179 |
| 752861 | 752860 | 581174 | 16529 |
| 2032721 | 2032722 | 1443527 | 13093 |

The two centers 30179 and 16529 are distinct. Thus two different digits cannot give both raw reads, even on a coarse ray where both individual readers fold. In fact **any two** of the three folding primes work. This is a two-observer construction, not a smaller single-prime relay. For the first two primes their joint full period divides 752860=20P, so a decoder can tabulate at most 20P rows (and only P rows on a fixed cofactor, if known). The actual next 37643 digit follows from the regular local return once that coarse 37643 address and signed branch are known. As [Ramanujan independently observed](https://github.com/eliottcassidy2000/math/blob/a5e94f4642dcb04c3d2109b3bbff05b830e4d082/research/ramanujan-collatz-pell-two-reflections-and-37643-relay.md), the first two primes together recover the signed branch too: at 752861 the ordinary and reflected collision exponents are all even (reflections 581174 and 204744, and the sign step is 376430). [Mod 5](https://github.com/eliottcassidy2000/math/blob/7efef696c36ae60df78fb5f4a344a7632675ad2e/research/collatz-pell-live-3137-digit-two-prime-relay.md) is cheaper for the branch alone. The prime ceiling concerns raw reads on the same seed, not [marked shifts at an unchanged prime](https://github.com/eliottcassidy2000/math/blob/5bbdeda50ceeb9bfbbaec2b36522a879b06da6c1/research/collatz-pell-225859-first-folded-relay-two-marked-reads.md).

For optimality, the only prime below 752861 carrying the factor P in its Pell order is 225859 (the candidate scan in the single-prime note, also replayed here). Suppose a bank uses that prime and any number of smaller primes lacking the factor, and fix one allowed coarse ray. Freeze every outside read by restricting e to one residue class modulo the least common multiple of their periods; this still leaves every digit mod P, as those periods are prime to P. At 225859 the order is 2P and ρ belongs to the cyclic group. Once the parity of e has been fixed, every noncentral digit has a distinct reflected partner: choose ±ρ to obtain the required parity of the exponent sum. So some pair of digits survives all the reads. This also rules out more than two reads below the same maximum prime.

The concrete transfer is the same as the [two-cut homometry obstruction](https://github.com/eliottcassidy2000/abstract-structures/blob/c8562de89788b34f2a4708e55397170228f3bde2/concepts/guarded-computation/singleton-clock-homometric-two-cut-decks.md): separately lossy observations become exact only when their collisions are compared at a shared input. Here, unlike an analogy, the obstructions are actual affine reflections with independently checkable constants.

```js

const output=console.log;
const mod=(x,p)=>(x%p+p)%p;
const mul=(a,b,p)=>[mod(a[0]*b[0]+6n*a[1]*b[1],p),mod(a[0]*b[1]+a[1]*b[0],p)];
const unit=[5n,2n],seed=[6n,1n],N=1396758314638357n;
function pw(n,p){let b=unit,a=[1n,0n];for(;n;n>>=1n,b=mul(b,b,p))if(n&1n)a=mul(a,b,p);return a;}
function pow(a,n,p){let b=1n;for(;n;n>>=1n,a=a*a%p)if(n&1n)b=b*a%p;return b;}
function inv(a,p){return pow(mod(a,p),p-2n,p);}

const P=37643n;
function isp(p){for(let d=2n;d*d<=p;d++)if(p%d===0n)return false;return p>1n;}
function ord(p){let o=p-(pow(6n,(p-1n)/2n,p)===1n?1n:-1n),n=o;for(let t=2n;t*t<=n;t++)if(n%t===0n){while(n%t===0n)n/=t;while(o%t===0n&&pw(o/t,p).join()==="1,0")o/=t;}if(n>1n)while(o%n===0n&&pw(o/n,p).join()==="1,0")o/=n;return o;}
function dlog(z,p,o){let n=BigInt(Math.ceil(Math.sqrt(Number(o)))),S=new Map,x=[1n,0n],jump=pw((o-n)%o,p);for(let i=0n;i<n;i++,x=mul(x,unit,p))S.set(x.join(),i);for(let j=0n;j<=n;j++,z=mul(z,jump,p)){const i=S.get(z.join());if(i!==undefined)return (j*n+i)%o;}return null;}
for(const p of [225859n,752861n,2032721n,3162011n]){const o=ord(p),rho=mul([6n,-1n],[6n,-1n],p).map(x=>mod(x*inv(30n,p),p)),d=dlog(rho,p,o),dd=dlog(rho.map(x=>mod(-x,p)),p,o);output([p,o,d,dd,d!==null?d%P:dd!==null?dd%P:null].map(String));}

const expected=[[225859n,67822n,30179n],[752861n,581174n,16529n],[2032721n,1443527n,13093n]];
for(const [p,d,r] of expected){
 const rho=mul([6n,-1n],[6n,-1n],p).map(x=>mod(x*inv(30n,p),p));
 if(pw(d,p).join()!==rho.join()||d%P!==r)throw Error("reflection");
}
const carrying=[];
for(let i=2n;i<=20n;i+=2n)for(const p of [i*P-1n,i*P+1n])if(p<=752861n&&isp(p)&&ord(p)%P===0n)carrying.push(p);
if(carrying.join()!=="225859,752861")throw Error("minimality");
```
