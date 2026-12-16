# 37643 is the least prime that reads the first fine 3137 digit

**Exact for the named length-32 Pell pair.** The [3137 relay](https://github.com/eliottcassidy2000/math/blob/b88a414cf31404ab6503efc4d18482fac82a852a/research/collatz-pell-3137-relays-first-live-523-digit.md) continues to **37643=12·3137−1**. Once the coarse address mod 3137 (and the Pell branch) is fixed, the address mod 37643 reads the first fine digit mod 3137² bijectively. The four independent coarse phase counts multiply to **333,052,153** on either branch. Their earlier fine reads are still determined by the coarse anchors, not additional free choices.

### Minimality and an analytic no-fold test

Write (U=5+2\sqrt6), (s=6+\sqrt6), and (z=sU^e) with norm 30. The seed address (B) is an affine transformation of (X^2), where (X=(z+\bar z)/2); its slope is a unit here. For a different good prime to relay a free 3137 digit, its norm-one orbit must have order divisible by 3137. Thus the prime must be ±1 mod 3137. The only smaller prime candidates are 12547 and 25097, but 6 is a quadratic residue at 12547 and a nonresidue at 25097. In each case the **actual** norm-one group order is the one not divisible by 3137.

At 37643 the order of (U) is exactly (2·3137). Fix exponent parity and let (H=\langle U^2\rangle), of odd order 3137. If two points of norm 30 have the same (X^2), they differ by a sign, conjugation, or both: the norm fixes (Y^2) too. Inside one coset of (H), a sign cannot collide. A conjugation, with either sign, can collide only when (s/\bar s\in\langle U\rangle), since the exponent changes that ratio only by (U^{2e}). The norm-one group is cyclic (a subgroup of the multiplicative group of a finite field), and the 6274th power of the ratio is ((18821,12448)\ne(1,0)) in the basis ((1,\sqrt6)). This proves no fold and also excludes an (X=0) or (Y=0) point. The same test works on either branch. Their *individual* address sets coincide because (U^{3137}=-1).

At 3137 the old return is (U^{3138}\equiv1+1786·3137\sqrt6\pmod{3137^2}), and both (X,Y) are units on the relevant coarse cells. On an exponent line (e=e_0+3138j) the next digit of (B) is therefore affine with unit slope in (j\bmod3137). The step on the new orbit retains all 3137 states; the same holds after imposing the older anchor and rung conditions because their phase periods have no 3137 factor. Each residue is realized by arbitrarily large exponents without changing the two named first meetings.

### The zero chain

On the critical 29 cell keep the zero choices (B\equiv122\pmod{523}) and (B\equiv11\pmod{3137}). Then on both branches,
[
 B\equiv11\pmod{3137^2}\quad\Longleftrightarrow\quad B\equiv14582\pmod{37643}.
]
The new prime is itself regular: (U^{6274}\equiv1+32412·37643\sqrt6\pmod{37643^2}). This proves a digit relay, not a new Collatz descent bound.

## Replay

```js
const mod=(x,p)=>(x%p+p)%p;
const mul=(a,b,p)=>[mod(a[0]*b[0]+6n*a[1]*b[1],p),mod(a[0]*b[1]+a[1]*b[0],p)];
const unit=[5n,2n],seed=[6n,1n],N=1396758314638357n;
function pw(n,p){let b=unit,a=[1n,0n];for(;n;n>>=1n,b=mul(b,b,p))if(n&1n)a=mul(a,b,p);return a;}
function pow(a,n,p){let b=1n;for(;n;n>>=1n,a=a*a%p)if(n&1n)b=b*a%p;return b;}
function inv(a,p){return pow(mod(a,p),p-2n,p);}
const prime=14755320499n,E=prime-1n;
const gcd=(a,b)=>b?gcd(b,a%b):a;

function check(ok,m){if(!ok)throw Error(m);}
function isp(p){for(let j=2n;j*j<=p;j++)if(p%j===0n)return false;return p>1n;}
const q=3137n,p=37643n,M=q*q;
const K=92064214136n,A=2n*3n**18n;
const label=(xy,m)=>mod((K+A*xy[0]**2n)*pow(prime,m-m/(m===M?q:m)-1n,m),m);
let earlier=[];
for(let r=5n;r<p;r+=2n)if(((r-1n)%q===0n||(r+1n)%q===0n)&&isp(r)){
 const g=pow(6n,(r-1n)/2n,r)===1n?r-1n:r+1n;
 check(g%q!==0n,"earlier relay");earlier.push(r);
}
check(earlier.join()==="12547,25097"&&isp(p)&&isp(q),"prime checks");
check(pw(q,p).join()==="37642,0"&&pw(2n,p).join()!=="1,0","order");
const ratio=mul(seed,seed,p).map(x=>x*inv(30n,p)%p);
function pairPower(a,e,m){
 let r=[1n,0n];for(;e;e>>=1n,a=mul(a,a,m))if(e&1n)r=mul(r,a,m);return r;
}
check(pairPower(ratio,2n*q,p).join()==="18821,12448","no conjugate fold");
check(pw(6274n,p*p).join()==="1,1220084916","regular");
const out=[];
for(const [e,b0] of [[1n,67n],[4n,154n]]){
 let a=mul(seed,pw(e,q),q),u=pw(6n,q);
 const roots=[];
 for(let j=0n;j<523n;j++,a=mul(a,u,q))if(label(a,q)===11n)roots.push(e+6n*j);
 check(roots.length===1,"coarse q");
 let e0=roots[0];while(e0%174n!==b0)e0+=3138n;
 let b=mul(seed,pw(e0,M),M),v=pw(91002n,M),c=mul(seed,pw(e0,p),p),w=pw(91002n,p);
 const D=new Set(),R=new Set();
 for(let j=0n;j<q;j++,b=mul(b,v,M),c=mul(c,w,p)){
  const bq=label(b,M),bp=label(c,p);
  check(bq%q===11n,"pinned lower digit");
  D.add((bq-11n)/q);R.add(bp);
  if(bq===11n)out.push([e0+91002n*j,bp].join());
 }
 check(D.size===Number(q)&&R.size===Number(q),"bijections");
}
check(out.join(";")==="202126123,14582;59389486,14582","zero addresses");
```
