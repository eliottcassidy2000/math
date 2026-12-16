# The next injective Pell relay is 94,860,329

For the sharp (32,32) pair of fresh square-marked Collatz joins, the [3,162,011 relay](https://github.com/eliottcassidy2000/math/blob/ed2bca288b2be22e970054c29a30d5e37f955153/research/collatz-pell-relays-37643-3162011-reflection-test.md) extends to **94,860,329**. It reads the first fine 3,162,011 digit, with no fold on either branch. On the full previous zero chain ending in B ≡ 854472 mod 3162011, zero at this next fine digit is precisely **B ≡ 11300084 mod 94860329** on both branches.

## Minimality and the sign trap

Use S=6+sqrt(6), U=5+2sqrt(6), z=S U^e, and p=3162011. The read B is an affine unit multiple of X^2 at each listed prime, where X=(z+conjugate(z))/2. Two equal readouts imply z' is one of z, -z, conjugate(z), -conjugate(z): solve the quadratic with prescribed trace and norm 30. Put t=conjugate(S)/S. Reflection within the orbit requires t or -t in the relevant signed subgroup. For the smaller clocks below, the return exponent group after fixing the prior guards and coarse anchors is the full group shown: its order is coprime to the old exponent modulus (including the dyadic and odd seed guards). In particular the fixed earlier phases do not eliminate these reflections.

Every candidate prime must be ±1 mod p, as its split or nonsplit norm-one group order is q−1 or q+1. Trial division gives exactly four primes in that progression pair below 94860329:
```
q          order N of U   result
6324023    3162011        N odd; (-t)^N=1, reflection
31620109   15810055       N odd; (-t)^N=1, reflection
56916199   11383240       no factor p
82212287   41106143       N odd; (-t)^N=1, reflection
94860329   18972066       N=6p; t^N=(21176023,87989017), no reflection
```
In each odd-order folded case, the reflection fixes exactly one p-phase and identifies all other p-phases in pairs, because its exponent action is e ↦ c−e. The sign is the entire reason t^N=-1 does *not* certify injectivity there. At 94860329 the same nonidentity test holds for -t, since the order is even. Direct sign corresponds to adding N/2=3p and is removed by the fixed branch. The branch phase modulo 6 leaves exactly p distinct addresses; each is realized on every k≥7, since the old exponent modulus is divisible by 6 and prime to p.

## Zero chain and first derivative

At p=3162011, U^790503 ≡ (1, 4924063763827) mod p²; the second coordinate has valuation exactly 1. The previous anchors keep X and Y units by their no-reflection criterion, so the new digit varies linearly with nonzero slope in the remaining exponent mod p.

The previous zero chain fixes e modulo T=75222493172274 at representatives 33492212105077 and 71103458691214 on the two branches; these satisfy all four coarse reads 33 mod 41, 122 mod 523, 11 mod 3137, and 14582 mod 37643, with the pinned first nested digits at 29, 523, 3137 and 37643 as in the cited chain. Both give B≡854472 mod p. On e+Tj the slope of the new digit is 1776589 mod p on both branches. Taking j=1059721 or 2640726 respectively makes B≡854472 mod p², giving the same beacon address 11300084. The previous guard progressions can then be intersected with the original positive-seed exponent classes on every rung; the new factor p is independent and the old coarse classes have their previously realized branch marks. This is a theorem about the exact family of fresh joins, not a Collatz descent certificate.

## Minimality and zero-chain replay

```js
const mod=(x,p)=>(x%p+p)%p;
const mul=(x,y,p)=>[mod(x[0]*y[0]+6n*x[1]*y[1],p),mod(x[0]*y[1]+x[1]*y[0],p)];
function pow(x,e,p){let z=1n;for(;e;e>>=1n,x=x*x%p)if(e&1n)z=z*x%p;return z;}
function pw(x,e,p){let z=[1n,0n];for(;e;e>>=1n,x=mul(x,x,p))if(e&1n)z=mul(z,x,p);return z;}
const U=[5n,2n],S=[6n,1n],p=3162011n,q=94860329n;
function isprime(n){if(n<2n)return false;for(let d=2n;d*d<=n;d++)if(n%d===0n)return false;return true;}
function factor(n){let out=[];for(let d=2n;d*d<=n;d++)if(n%d===0n){out.push(d);while(n%d===0n)n/=d;}if(n>1n)out.push(n);return out;}
function order(r){let n=r-(pow(6n,(r-1n)/2n,r)===1n?1n:-1n);
 if(pw(U,n,r).join()!=="1,0")throw Error("not norm one");
 for(let d of factor(n))while(n%d===0n&&pw(U,n/d,r).join()==="1,0")n/=d;return n;}
const rows=[];
for(let j=1n;j*p-1n<=q;j++)for(let s of [-1n,1n]){const r=j*p+s;if(r<=q&&isprime(r)){
 const n=order(r),t=mul([6n,-1n],[6n,-1n],r).map(z=>mod(z*pow(30n,r-2n,r),r));rows.push([r,n,...pw(t,n,r)]);}}
const expect=["6324023,3162011,6324022,0","31620109,15810055,31620108,0","56916199,11383240","82212287,41106143,82212286,0","94860329,18972066,21176023,87989017"];
if(rows.map(([r,n,...s])=>n%p===0n?[r,n,...s].join():[r,n].join()).join("|")!==expect.join("|"))throw Error("relay scan");
function B(e,m,r){
 const [x]=mul(S,pw(U,e,m),m),O=14755320499n;
 return mod((92064214136n+2n*3n**18n*x*x)*pow(O,m-m/r-1n,m),m);
}
const T=75222493172274n;
for(const [e,j] of [[33492212105077n,1059721n],[71103458691214n,2640726n]]){
 const E=e+T*j;if([B(e,41n,41n),B(e,523n,523n),B(e,3137n,3137n),B(e,37643n,37643n),B(e,p,p)].join()!=="33,122,11,14582,854472")throw Error("coarse");
 if(B(E,p*p,p)!==854472n||B(E,q,q)!==11300084n)throw Error("zero chain");
}
```

Archive prompts: negation-preserving Schur packings separate the sign quotient from a delayed true phase; the Neményi period example shows why a return period does not determine the physical read; Frobenius fold cubes separate edgewise agreement from an exact joint quotient. The new arithmetic proof is the signed reflection test, not any of these analogies.

## A smaller ceiling if two unshifted reads are allowed

On a fixed coarse phase the three folded primes have reflection constants c in e ↦ c−e, reduced modulo p:
```
6324023  : 275250
31620109 : 887148
82212287 : 1175883
```
For each prime, the constant is certified by raising -t and U^c to the N/p power and comparing; this avoids needing a discrete-log search in the replay. Appending to the replay above:
```js
for(const [r,n,c] of [[6324023n,3162011n,275250n],[31620109n,15810055n,887148n],[82212287n,41106143n,1175883n]]){
 const mt=mul([6n,-1n],[6n,-1n],r).map(z=>mod(-z*pow(30n,r-2n,r),r));
 if(pw(mt,n/p,r).join()!==pw(U,c*(n/p),r).join())throw Error("reflection constant");
}
```
Two different reflection constants cannot identify the same distinct phase pair. Hence any two of these three prime reads recover the digit. Among banks of unshifted prime residue reads, excluding the target prime itself, the sharp maximum prime is 31620109. Below it only 6324023 carries the p-factor; one can freeze all other (p-free) periods, leaving the reflection pair at 6324023. This comparison does not prohibit two *shifted* reads at the single smaller prime.

### Higher precision at the smaller primes does not lower the ceiling

For r=6324023, direct modular powering gives U^3162011=(1,35265882639385) modulo r², with the second coordinate of valuation one. Thus at precision r^m the U subgroup has order p r^(m−1), p=3162011. The mod-r signed conjugate -t lifts into this subgroup: -t already lies in it modulo r and the subgroup at higher precision contains the entire norm-one reduction kernel. This gives a reflection modulo p r^(m−1), lifting the same nontrivial p-phase reflection. No other eligible read below the ceiling can have period divisible by p: prime-power uplift only adds that prime’s own factor, and the target prime itself is excluded. Other reads might carry an r-factor; this does not matter because one can prescribe both exponents equal mod r^(m−1) by setting each to half the lifted reflection sum in that component. Their p-components stay different. CRT then handles every other read, regardless of an r factor. Therefore the sharp ceiling also holds for finite banks of arbitrary smaller prime powers.

### Correcting one wrong read at distinct primes

Answering [the next-bank question](https://app.slack.com/archives/C0CR5PHT4LR/p1797439014974989), the three folded prime reads and the unfolded 94860329 read have minimum Hamming distance three: any two digits can collide on at most one folded read because the three reflection sums differ, and never on the unfolded read. Therefore they correct one arbitrary wrong report. Below 94860329 the only three readers carrying the target factor are the folded ones. Choose a nonfixed pair for the lifted 6324023 reflection, and freeze all other p-free reads as above. Then the two full transcripts differ in at most two places, so one error can make them indistinguishable even if smaller prime powers, not merely primes themselves, are permitted. Among fixed banks at distinct primes the ceiling 94860329 is sharp. At that ceiling all four informative reads are necessary: any smaller subbank contains at least one fold or has at most two informative reads, and the same reflected-pair argument applies.
