# A two-prime bank reads the live 3137 digit and the signed branch

Extend the [3137 relay](https://github.com/eliottcassidy2000/math/blob/b88a414cf31404ab6503efc4d18482fac82a852a/research/collatz-pell-3137-relays-first-live-523-digit.md) on the [actual square-join family](https://github.com/eliottcassidy2000/math/blob/559fe5ecfbd75fc8280cc6d37c821e002a9dd6df/research/collatz-shared-seed-raw-square-joins-sharp-32.md). In norm-30 coordinates write X+Y√6=(6+√6)(5+2√6)^e. Given the branch and the coarse 3137 mark, e is fixed mod 3138. The regular return (1,1786·3137) mod 3137² and XY nonzero make the first live digit affine with unit slope in (e−e₀)/3138 mod 3137.

The actual rung condition forces e=0 or 5 mod 8: B=(92064214136+2·3^18 X²)/14755320499 is 0 mod 256, checked in its eight phases. These phase classes are distinct branches (even and odd). On each class, e=a+8j with 0≤j<3137, the following raw seed residues have these numbers of distinct addresses:

| e mod 8 | mod 12547 | mod 25097 | ordered pair |
|---:|---:|---:|---:|
| 0 | 1796 | 1808 | 3137 |
| 5 | 2579 | 2898 | 3137 |

The two ordered-pair sets are disjoint. The combined reader therefore recovers the branch as well as the live 3137 digit. In particular, on the [all-precision branch blind spot of the older anchors](https://github.com/eliottcassidy2000/math/blob/b9917f1092c181c13581267cfef5e7da1ef21f86/research/heraclitus_collatz_pell_523_29_branch_blind_spot_all_precisions.md), this bank still resolves the branch. All phase choices on a fixed rung and signed branch are attained by CRT, because 3137 is coprime to the original rung period and earlier anchor periods.

For a *single* branch-conditioned raw read, the first prime that works on both branches is **94111**, whose Pell order is 94110 and whose branch address lists are injective on e=1 or 4 mod 6 (15685 states each). Its extra factor five is not needed to decode the 3137 digit. For minimality, a working period must contain the free factor 3137; the norm-one unit group order divides p±1 away from 2 and 3. The replay checks every candidate through 94111. Among the smaller candidates with usable order, 12547 and 25097 fold already on the even e mod 8 class, 81563 folds on the even branch, and 94109 folds on e=4 mod 6; the extra factors 13 and 5 of those last two orders are not fixed by the earlier anchor or rung guards. The pair of small reads is not asserted to minimize sum/product of primes among all two-read banks.

The [clock cut-deck example](https://github.com/eliottcassidy2000/abstract-structures/blob/c8562de89788b34f2a4708e55397170228f3bde2/concepts/guarded-computation/singleton-clock-homometric-two-cut-decks.md) motivates comparing simultaneous addresses rather than marginal counts; the [signed exponent census](https://github.com/eliottcassidy2000/math/blob/98f8f343610795f6fe5de3d2393cfebdbd0898ee/research/collatz-sharp32-pell-join-exact-logarithmic-count.md) supplies actual witnesses on each phase, not independent reads on different seeds. This is a readout of the fixed witness family, not a proof of Collatz.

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

const F=3137n;
const lab=(e,p)=>label(mul(seed,pw(e,p),p)[0],p);
for(const a of [0n,5n]){
 let M=new Map, A=new Map,B=new Map; for(let j=0n;j<F;j++){let e=a+8n*j, x=lab(e,12547n),y=lab(e,25097n), key=x+":"+y;for(const [m,k] of [[M,key],[A,String(x)],[B,String(y)]]){if(!m.has(k))m.set(k,[]);m.get(k).push(Number(j));}}
 for(let o of [A,B,M])output([Number(a),o.size,[...o.values()].filter(v=>v.length===2).length,[...o.values()].find(x=>x.length>1)]);
}
const p=94111n;for(let a of [1n,4n]){let S=new Set;for(let j=0n;j<15685n;j++)S.add(String(lab(a+6n*j,p)));output([Number(a),S.size]);}

function isp(p){for(let d=2n;d*d<=p;d++)if(p%d===0n)return false;return p>1n;}
for(let p=3n;p<=94111n;p+=2n)if(((p-1n)%F===0n||(p+1n)%F===0n)&&isp(p)){
 let o=p-(pow(6n,(p-1n)/2n,p)===1n?1n:-1n);
 if(pw(o,p).join()!=="1,0")throw Error('order');
 for(let d=2n;d<=o;d++)while(o%d===0n&&pw(o/d,p).join()==="1,0")o/=d;
 if(o%F===0n){
  const d=gcd(o,6n*2n**20n),a=p===94109n?4n:0n,S=new Map;
  for(let i=0n;i<o/d;i++){const e=a+d*i,k=String(lab(e,p));if(!S.has(k))S.set(k,new Set);S.get(k).add(String(e%F));}
  output([String(p),String(o),[...S.values()].filter(s=>s.size>1).length]);
 }else output([String(p),String(o)]);
}
const bank=a=>new Set(Array.from({length:3137},(_,j)=>{const e=a+8n*BigInt(j);return lab(e,12547n)+":"+lab(e,25097n);}));
const C0=bank(0n),C5=bank(5n);
if(C0.size!==3137||C5.size!==3137||[...C0].some(k=>C5.has(k)))throw Error('combined bank');
const phases=[];for(let e=0n;e<8n;e++){const [x]=mul(seed,pw(e,256n),256n);if((92064214136n+2n*3n**18n*x*x)%256n===0n)phases.push(e);}
if(phases.join()!=="0,5")throw Error('phases');

```
