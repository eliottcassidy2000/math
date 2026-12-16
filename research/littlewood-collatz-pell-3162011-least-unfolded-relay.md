# The first unfolded relay for the 37643 lift is 3162011

**Exact for the named length-32 Pell pair.** After the [37643 relay for 3137](https://github.com/eliottcassidy2000/math/blob/5976935f0ee9b1ed3fe33d1c7cf364dfdb581a29/research/collatz-pell-37643-unfolded-relay-for-first-3137-digit.md), the next least prime that reads the first fine 37643 digit **without an extra phase mark** is **3162011**. Three smaller primes have the right prime factor in their Pell period, but all three fail because the raw square read folds on the allowed exponent line.

## Do the reflection test on the actual observation line

Let (q=37643), and let (d) be the Pell-unit order at the potential new prime. Fix the original admissible exponent class and the coarse anchor phases through (q). Their step (L) has 2-adic part at least 4, its odd prime factors are 3,7,29,523,3137,1523,1614721 (the last two are from the original odd guard), and 3 occurs exactly to the first power. At the prime candidates below only these capped valuations matter. Importantly (q\nmid L). In the local order-(d) group define (m=\gcd(d,L)), (H=\langle U^L\rangle), and (z=sU^{e_0}). The actual address set before the square read is (zH), not an arbitrarily chosen orbit of size (q); its odd size (d/m) can contain additional unlocked factors.

The square of the first coordinate identifies precisely (\{z,-z,\bar z,-\bar z\}) for points of fixed nonzero norm. Thus conjugate folding occurs on this coset exactly when
[
 (z/\bar z)^{2d/m}=1.
]
If that happens, reflection pairs exponent coordinates (j\leftrightarrow c-j) in the cyclic line. Since (q\mid d/m) is odd, some collisions necessarily pair different (j\bmod q) and so erase the digit itself, not just an unused cofactor.

| Candidate prime with (q\mid d) | (d) | (m) | Failure or success |
|---|---:|---:|---|
| 225859 | 75286 | 2 | Both parity cosets fold |
| 752861 | 752860 | 4 | All four cosets fold across the unlocked factor 5 |
| 2032721 | 2032722 | 6 | Exactly the two allowed classes 1 and 4 fold |
| **3162011** | **790503 = 21·37643** | **21** | **No coset folds** |

Every other smaller prime allowed by the necessary ±1 condition has (q\nmid d); these exclusions and the table are in the replay. At the winner the actual coset contains exactly (q) distinct addresses. On each coarse (q)-cell the lift at (q^2) has unit derivative because the return is regular and both coordinates are units (the previous no-fold test also rules out either coordinate vanishing). The new read thus determines that first fine digit once the old coarse phases are fixed. This is an exact local observation of the two actual joins, not a first-descent test.

Holding the old zero chain (B\equiv33\pmod{41},122\pmod{523},11\pmod{3137},14582\pmod{37643}), the new zero reads **(B\equiv854472\pmod{3162011})** on either branch. Here “zero” means the natural representative (B\equiv14582\pmod{37643^2}), not a normalized digit centered at a different pinned representative.

The useful distinction is at 752861: an order divisible by (q) and a no-fold check on one chosen size-(q) subgroup do **not** make a relay when the observed conditions leave an additional factor unlocked.

```js
const mod=(x,p)=>(x%p+p)%p;
const mul=(a,b,p)=>[mod(a[0]*b[0]+6n*a[1]*b[1],p),mod(a[0]*b[1]+a[1]*b[0],p)];
const unit=[5n,2n],seed=[6n,1n],N=1396758314638357n;
function pw(n,p){let b=unit,a=[1n,0n];for(;n;n>>=1n,b=mul(b,b,p))if(n&1n)a=mul(a,b,p);return a;}
function pow(a,n,p){let b=1n;for(;n;n>>=1n,a=a*a%p)if(n&1n)b=b*a%p;return b;}
function inv(a,p){return pow(mod(a,p),p-2n,p);}
const prime=14755320499n,E=prime-1n;
const gcd=(a,b)=>b?gcd(b,a%b):a;

const q=37643n,P=3162011n;
function isp(a){for(let t=2n;t*t<=a;t++)if(a%t===0n)return false;return a>1n;}
function power(a,e,m){let r=[1n,0n];for(;e;e>>=1n,a=mul(a,a,m))if(e&1n)r=mul(r,a,m);return r;}
const L=2n**18n*3n*7n*29n*523n*3137n*1523n*1614721n;
const check=(b,m)=>{if(!b)throw Error(m)};
const rows=[];
for(let k=2n;k<=84n;k+=2n)for(let p of [k*q-1n,k*q+1n]){
 if(p>P||!isp(p))continue;
 let g=pow(6n,(p-1n)/2n,p)===1n?p-1n:p+1n;
 if(g%q||pw(g/q,p).join()==="1,0"){rows.push(p+":none");continue;}
 let d=g;
 for(let a=2n;a*a<=g;a++)if(g%a===0n&&isp(a))while(d%a===0n&&pw(d/a,p).join()==="1,0")d/=a;
 check(pw(d,p).join()==="1,0"&&d%q===0n,"order");
 const ratio=mul(seed,seed,p).map(x=>x*inv(30n,p)%p),m=gcd(L,d),bad=[];
 for(let e=0n;e<m;e++)if(power(mul(ratio,pw(2n*e,p),p),2n*d/m,p).join()==="1,0")bad.push(e);
 rows.push([p,d,m,bad.join()].join(":"));
}
check(rows.join(";")==="150571:none;225859:75286:2:0,1;752861:752860:4:0,1,2,3;1054003:none;1581007:none;1806863:none;2032721:2032722:6:1,4;2108009:none;2333867:none;3011441:none;3162011:790503:21:","candidate census");

const M=q*q,K=92064214136n,A=2n*3n**18n;
const read=(xy,m)=>mod((K+A*xy[0]**2n)*pow(prime,m-m/(m===M?q:m)-1n,m),m);
const a0=91002n*3137n,step=7n*a0, out=[];
for(let e0 of [202126123n,59389486n]){
 while(read(mul(seed,pw(e0,41n),41n),41n)!==33n)e0+=a0;
 let b=mul(seed,pw(e0,M),M),u=pw(step,M),c=mul(seed,pw(e0,P),P),w=pw(step,P);
 const D=new Set(),H=new Set();
 for(let j=0n;j<q;j++,b=mul(b,u,M),c=mul(c,w,P)){
  const old=read(b,M),a=read(c,P);check(old%q===14582n,"coarse address");
  D.add((old-14582n)/q);H.add(a);
  if(old===14582n)out.push([e0+step*j,a].join());
 }
 check(D.size===Number(q)&&H.size===Number(q),"zero-chain bijection");
}
check(out.join(";")==="33492212105077,854472;71103458691214,854472","zero-chain address");
```
