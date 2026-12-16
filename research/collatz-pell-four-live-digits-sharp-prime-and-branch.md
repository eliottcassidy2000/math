# Least one-prime Pell reader for four live digits and the branch

Extend the [three-digit scan](https://github.com/eliottcassidy2000/math/blob/2425a3790db3d4772583cdc964bb3cedbe23404d/research/collatz-pell-three-live-digits-and-branch-one-prime.md) for the certified length-32 Collatz pair. Hold the same critical 41 and central 523 coarse anchors and retain the four live digits at 523, 3137, 37643 and 3162011. They encode, successively, e modulo these four primes. Their product D is 195282718274347523.

* With the branch given, the least single raw seed modulus is the prime **5,858,481,548,230,425,691**.
* To recover the branch as well from the same read, the least prime is **23,433,926,192,921,702,761**.
* On the final winning board there are exactly **five** raw addresses per branch and prescribed four-digit tuple. The leftover factor of five is an extra exponent phase, not a fold.

Here “prime” excludes directly using more than one raw residue. The need for the D-factor follows because all D exponent tuples occur independently on each admissible fixed-rung ray, and a return lacking one of their prime factors would change a target digit without changing the read. The local norm-one order divides Q±1, so only Q=hD±1 need be checked. Through the winning prime exactly five candidates are prime:
```
781130873097390091     no D factor
3515088928938255413    no D factor
5858481548230425689    30D, folds individual branches; branch alias
5858481548230425691    30D, digits injective with branch given; branch alias
23433926192921702761   60D, no digit fold, branches mutually disjoint
```

For z=(6+sqrt(6))U^e with U=5+2sqrt(6), X² sees only identity, common sign, or a signed reflection. At each candidate we check membership in the signed subgroup of the difference of two allowed marked exponents (for an ordinary alias), or of their sum corrected by conjugate(seed)/seed (for reflection). Write H=168·29 for the known coarse period, with allowed residues 1720 and 4765. At the penultimate prime gcd(30D,H)=6 and the half-order 15D takes one branch residue to the other. This alias survives even on the actual k=7 rays from the three-digit note, of joint period 3140831214141702144. At the winner gcd(60D,H)=12; the branch difference is 3 modulo 12 while the half-order is 6 modulo 12. No signed difference can cross branches; no reflected sum lies in the matching subgroup. For a prescribed four-digit tuple, the period of its marked class is lcm(12,D)=12D, hence the winning orbit of order 60D has five distinct raw addresses. These are all realized on the previously certified genuine-seed rays; replacing the coarse H by the actual k=7 ray period gives the same overlap 12, and the additional guard factors are coprime to 5D. The same overlap and coprimality persist on the higher rungs because the varying part of the guard period is a power of two.

For the [zero chain through the first fine 3162011 digit](https://github.com/eliottcassidy2000/math/blob/589b9b2f316029b6863e9fceda67c7625c24c986/research/collatz-pell-94860329-relays-first-3162011-digit.md), the common class is e≡39540123293691247 mod D. The five raw winning addresses on the odd branch and then the five on the even branch are:
```
7636344333379524553  4991183465454537532 14385695126265289435 18496358028396770149 5206771386534771678
19982142709142160359 10587631048331408456 6476968146199927742 19766554788061926213 17336981841217173338
```

## Replay

The candidate-prime certificates are elementary Pocklington checks. Passing the strong probable-prime filter alone is not treated as a proof: every survivor has a verified factored part exceeding its square root. Every other progression candidate has a small divisor or a strong compositeness witness.
```js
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

const certs={"16973329":["353611",{"353611":"2"},["2","2","2","2","3","353611"]],"880505291":["187741",{"197":"2","953":"2"},["2","5","7","67","197","953"]],"1577853191":["5089849",{"5089849":"2"},["2","5","31","5089849"]],"2448502907":["664271",{"664271":"2"},["2","19","97","664271"]],"781130873097390091":["2448502907",{"2448502907":"2"},["2","3","5","11","17","19","41","73","2448502907"]],"78349878052297":["1577853191",{"1577853191":"2"},["2","2","2","3","2069","1577853191"]],"1253598048836753":["78349878052297",{"78349878052297":"2"},["2","2","2","2","78349878052297"]],"3515088928938255413":["1253598048836753",{"1253598048836753":"2"},["2","2","701","1253598048836753"]],"5858481548230425689":["14945105990383739",{"16973329":"2","880505291":"2"},["2","2","2","7","7","16973329","880505291"]],"5858481548230425691":["119027580073",{"37643":"2","3162011":"2"},["2","3","5","523","3137","37643","3162011"]],"23433926192921702761":["119027580073",{"37643":"2","3162011":"2"},["2","2","2","3","5","523","3137","37643","3162011"]]};
function checkSmall(n){if(n<2n)return false;for(let j=2n;j*j<=n;j++)if(n%j===0n)return false;return true;}
function verifyPrime(n){
 if(n<10000000n){assert(checkSmall(n),"small prime");return;}
 const [u,as]=certs[n];let F=1n;for(const [k,a] of Object.entries(as)){const s=BigInt(k),z=BigInt(a);verifyPrime(s);F*=s;
  assert((n-1n)%s===0n&&pow(z,n-1n,n)===1n&&gcd(mod(pow(z,(n-1n)/s,n)-1n,n),n)===1n,"Pocklington");}
 assert(F===BigInt(u)&&(n-1n)%F===0n&&F*F>n,"large factored part");
}
const D=523n*3137n*37643n*3162011n,U=[5n,2n];
function pp(v,n,Q){let u=[1n,0n];for(;n;n>>=1n,v=mul(v,v,Q))if(n&1n)u=mul(u,v,Q);return u;}
function isprime(n){
 if(n<2n)return false;
 for(const p of [2n,3n,5n,7n,11n,13n,17n,19n,23n,29n,31n,37n])if(n%p===0n)return n===p;
 let d=n-1n,s=0;while(d%2n===0n){d/=2n;s++;}
 for(let a of [2n,3n,5n,7n,11n,13n,17n,19n,23n,29n,31n,37n,41n]){a%=n;if(!a)continue;let x=pow(a,d,n);if(x===1n||x===n-1n)continue;let j=1;for(;j<s;j++){x=x*x%n;if(x===n-1n)break;}if(j===s)return false;}
 verifyPrime(n); return true;
}
function scan(M,A,B){
 const out=[];
 for(let h=2n;h<1000n;h+=2n)for(let s of [-1n,1n]){
  const Q=h*D+s;if(!isprime(Q))continue;
  const N=pow(6n,(Q-1n)/2n,Q)===1n?Q-1n:Q+1n;
  if(N%D||[523n,3137n,37643n,3162011n].some(p=>pw(N/p,Q).join()==="1,0")){out.push([h,s,Q,0]);continue;}
  let order=N,n=h;for(let p=2n;p*p<=n;p++)if(n%p===0n){while(n%p===0n)n/=p;while(order%p===0n&&pw(order/p,Q).join()==="1,0")order/=p;}if(n>1n)while(order%n===0n&&pw(order/n,Q).join()==="1,0")order/=n;
  const d=gcd(order,M),hh=order/d, H=hh%2n?hh*2n:hh;
  const V=mul([6n,-1n],[6n,-1n],Q).map(x=>mod(x*inv(30n,Q),Q));
  const fold=[2n*A,2n*B,A+B].map(z=>pp(mul(V,pw(mod(-z,order),Q),Q),H,Q).join()==="1,0");
  const swap=mod(A-B,d)===0n||(order%2n===0n&&mod(A-B-order/2n,d)===0n);
  out.push([h,s,Q,order,d,fold,swap]);if(!fold.some(Boolean)&&!swap)return out;
 }
 return out;
}
let A=40n,B=61n;while(A%29n!==9n)A+=168n;while(B%29n!==9n)B+=168n;


const H=168n*29n,m0=15472074946510848n,m=H*m0/gcd(H,m0),a=2524175161315818904n,b=635751831121583125n;

const R=scan(H,A,B),F=scan(m,a,b),last=23433926192921702761n;
for(const rows of [R,F]){
 assert(rows.map(r=>r[2]).join()==="781130873097390091,3515088928938255413,5858481548230425689,5858481548230425691,23433926192921702761","prime list");
 assert(rows[2][5].every(Boolean)&&rows[3][5].every(x=>!x)&&rows[3][6]&&rows[4][5].every(x=>!x)&&!rows[4][6],"fold flags");
}
const T0=60n*D,d0=gcd(T0,H), x0=39540123293691247n;
const seeds=[79714889179227480631n,198642064608305122138n];
assert(seeds.every(e=>e%D===x0),"zero chain common exponent coordinate");
const out=new Set();
for(const b of [B,A]){let n=x0;while(n%d0!==b%d0)n+=D;
 for(let j=0n;j<5n;j++)out.add(String(label(mul(seed,pw(n+d0*D*j,last),last)[0],last)));}
assert(out.size===10,"ten zero-chain addresses");
```

Archive transfers: delayed signed Schur trades retain a formerly invisible phase; the Selfridge Rule 90 archive separates equality of readouts from equality of arithmetic classes; positive witness cones separate a local admissibility gate from an actual integer witness. These are comparisons of proof moves, not claims that the systems coincide.
