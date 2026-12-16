# The Pell digit relay can continue indefinitely with at most one marked bit per link

The sharp square-join family already has explicit unmarked relays [523→3137](https://github.com/eliottcassidy2000/math/blob/b88a414cf31404ab6503efc4d18482fac82a852a/research/collatz-pell-3137-relays-first-live-523-digit.md) and [3137→37643](https://github.com/eliottcassidy2000/math/blob/7d53e973eb77458ab20055018517c91f0e9199a6/research/collatz-pell-37643-first-live-3137-digit.md). There is an elementary **unconditional existence theorem for arbitrarily long marked relay chains**. It does not claim that the raw seed read is unconditionally injective at every new relay. The first candidate after 37643, namely 225859, gives a precise example of the unavoidable one-bit fold at that particular prime.

## A primitive cyclotomic factor produces a new relay

Write U=5+2√6, P=14755320499, and α=6+√6 in the norm-30 frame. For any odd prime q≥37643 form the ordinary integer
`
 S_q = U^(-(q−1)/2) Φ_q(U)
     = 1 + Σ_(j=1)^((q−1)/2) (U^j+U^(-j)).
`
Each symmetric term is integral by the recurrence with trace 10, and S_q>q. At a prime p dividing S_q the unit U satisfies U^q=1 on reduction. The prime 2 does not divide S_q (reduce U to 1); the prime 3 does not divide it (reduce U to −1 in the residue field of the ramified ring). For every odd p, U−1 is invertible, since its norm is −8. In particular the characteristic q cannot divide S_q: there Φ_q(U)=(U−1)^(q−1). Thus every divisor p has exact unit order q and is a good prime distinct from q. Neither 5 nor P can occur, since their unit orders are 4 and P−1. The order q divides p−1 or p+1, and p is odd, so p≥2q−1>q.

Fix an admissible exponent progression whose current modulus is prime to q. At the new prime p its q phases sweep one full U orbit. The raw B read is a unit multiple of X² plus a constant, where X+Y√6=αU^e. If two phases have the same read then the norm equation gives Y² equal too. Their pairs differ by overall sign, conjugation, or minus conjugation. Overall sign cannot occur within an odd-order orbit. Of the two conjugation signs, at most one can take the orbit to itself, since their ratio would be −1. Thus every raw B fiber has size at most two. If a conjugation sign survives, it acts on e mod q as a reflection e↦s−e, fixes exactly one state, and pairs all other states. A single bit distinguishing the sign of the coordinate which changes (zero is the fixed case) makes the read injective. If neither conjugation sign survives no extra bit is needed.

## Why the relay can be iterated

At a regular coarse phase mod q, both X and Y are units. An integral first return of U there has imaginary coefficient of some finite positive valuation t; its real-coordinate excess has valuation 2t by norm one. An exponent increment by one return changes B first at depth t, with unit linear coefficient. Multiplication of the return exponent by q adds one degree of q-adic precision. Therefore its first live digit is an invertible affine function of e mod q at the fixed coarse q phase, provided the existing modulus is prime to q. The new marked prime p of exact order q reads that digit.

When choosing the coarse p phase for continuation, avoid the at most four states with either Pell coordinate zero. There is room since the phase set has q>4 elements. After fixing the current digit, the new exponent modulus adds q, not p, and the same argument starts at p. The initial fixed rung/odd guard modulus has odd prime factors 3,1523,1614721. The only potential larger inherited factor is 1614721, for which neither neighboring group order contains a prime ≥37643 (1614720=2^7·3·5·29² and 1614722=2·797·1013). Hence the successive larger target primes are new to the precision budget. At every finite stage CRT yields a progression of positive exponents, with both square sums and exact first meetings preserved by taking a sufficiently large representative. **This is a tower of finite marked realizations, not a claim that one finite seed realizes infinitely many arbitrarily prescribed digits.**

## Concrete folded and unfolded options after 37643

At p=225859=6·37643+1 the order is 2·37643. This is the least eligible prime for the next digit (the earlier prime candidate 150571 has order 150570). In a fixed exponent parity the half-period sign is unavailable, but the conjugate ratio (7−2√6)/5 is U^67822. This even reflection preserves either branch. On each branch there are therefore exactly 18822 addresses, a single singleton at B=157009 and 18821 two-fibers. At the singleton Y=0; everywhere else the sign bit of Y resolves the pair. This gives a smaller marked alternative to [the unmarked relay at 3162011](https://github.com/eliottcassidy2000/math/blob/main/research/collatz-pell-3162011-first-unfolded-relay-for-37643.md), whose order 21·37643 has neither sign of the conjugate quotient in its subgroup. No unmarked injectivity is being asserted at 225859.

The statement is about this Pell witness family and its marked coordinate; it proves no general Collatz descent.

## Finite replay of the concrete relay

```js
const output=console.log;
const mod=(x,p)=>(x%p+p)%p;
const mul=(a,b,p)=>[mod(a[0]*b[0]+6n*a[1]*b[1],p),mod(a[0]*b[1]+a[1]*b[0],p)];
const unit=[5n,2n],seed=[6n,1n],N=1396758314638357n;
function pw(n,p){let b=unit,a=[1n,0n];for(;n;n>>=1n,b=mul(b,b,p))if(n&1n)a=mul(a,b,p);return a;}
function pow(a,n,p){let b=1n;for(;n;n>>=1n,a=a*a%p)if(n&1n)b=b*a%p;return b;}
function inv(a,p){return pow(mod(a,p),p-2n,p);}
const prime=14755320499n,E=prime-1n;
const gcd=(a,b)=>b?gcd(b,a%b):a;
const assert=(x,m)=>{if(!x)throw Error(m);};
const q=1614721n;
for(let j=2n;j*j<=q;j++)assert(q%j!==0n,"factor prime");
assert(E%q===0n&&q*q>prime&&pow(2n,E,prime)===1n&&gcd(pow(2n,E/q,prime)-1n,prime)===1n,"prime certificate");
assert(E%9n!==0n&&E%3n===0n&&pw(E,prime).join()==="1,0"&&pw(E/3n,prime).join()!=="1,0","order divisible by 3");
const starts=[4920977179n,5666050279n,12298637428n,13043710528n];
const target=9n*60586259651158916n,states=new Set;
for(const j of starts){const [x,y]=mul(seed,pw(j,prime),prime);assert(j%3n===1n&&mod(x*x-target,prime)===0n,"marked odd phase");states.add([x,y].join());}
assert(states.size===4,"four roots");
const h=3n**21n,G=2n**32n+h,C=34809077711n;
function label(x,p){return mod(2n*(x*x*h+9n*(C+7n*G))*inv(27n*G,p),p);}
const w="00100011011011011111111111001011",v="00001011111111101111111100001011";
function five(B,p){
 const n=mod(B-5n,p),y=mod(3n*B*inv(2n,p)-7n,p),z=mod(9n*B*inv(4n,p)-10n,p);
 function rival(x,W){for(const b of W)x=mod(b==="0"?2n*x:(2n*x-1n)*inv(3n,p),p);return x;}
 return [n,y,z,rival(y,w),rival(z,v)];
}

function isp(p){for(let d=2n;d*d<=p;d++)if(p%d===0n)return false;return p>1n;}
const source=37643n,p=225859n,o=2n*source;
for(const z of [2n,3n,1523n,1614721n])assert(pw(E/z,prime).join()!=="1,0","P order");
assert(1614720n===128n*3n*5n*29n**2n&&1614722n===2n*797n*1013n,"excluded inherited relay");
assert(isp(p)&&pw(o,p).join()==="1,0"&&pw(source,p).join()==="225858,0"&&pw(2n,p).join()!=="1,0","minimal folded order");
for(let r=3n;r<p;r+=2n)if((r-1n)%source===0n||(r+1n)%source===0n)if(isp(r)){
 assert(r===150571n&&pw(150570n,r).join()==="1,0","smaller candidates");
}
assert(pw(67822n,p).join()===[mod(7n*inv(5n,p),p),mod(-2n*inv(5n,p),p)].join(),"reflection");
for(const j of [71554n,33911n]){const a=mul(seed,pw(j,p),p);assert(a[1]===0n&&label(a[0],p)===157009n,"true fixed singleton");}
output("Order, reflection and singleton certified.");

```
