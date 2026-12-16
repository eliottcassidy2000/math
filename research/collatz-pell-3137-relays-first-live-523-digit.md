# The smallest relay for the first live 523 digit is the prime 3137

The actual length-32 shared Pell pair carries a longer chain: **41 reads the first live 7-adic digit; 523 reads the first critical square digit at 29; 3137 reads the first live 523-adic digit.** The earlier links are [the 7/29 fold](https://github.com/eliottcassidy2000/math/blob/37aa7112881040c3f69799b486976d8fb48bc7fb/research/collatz-pell-delayed-seven-digit-and-quadratic-29-fold.md) and [Euler's 523 clock](https://github.com/eliottcassidy2000/math/blob/08f87934132b2706f4dcc1752f4da58227eab06a/research/collatz-pell-523-early-return-locks-29-square-fold.md).

## The next link and its minimality

In norm-30 coordinates (X,Y), B is an affine function of X² with unit slope at the primes here. The prime 3137=6·523−1 is the smallest good prime where U=5+2√6 can have order divisible by 523. The norm-one group over F_p has order p−1 or p+1 according as 6 is a square or nonsquare, so such a prime must be ±1 mod 523. The smaller odd candidates 1045,1047,2091,2093 are composite. At 3137, U has exact order 3138 and U^3138=(1,5602682) mod 3137², with 5602682=1786·3137. A read on fewer than 523 exponent states cannot recover this free 523 digit on a fixed coarse phase.

In either allowed exponent class e≡1,4 mod 6 the 523 states mod 3137 have pairwise distinct B and both X,Y are units, as checked below. Hence B mod 3137 reads e mod 523 on the chosen branch. The two branches yield identical B sets, also seen by shifting e by 1569, which negates both coordinates.

Now specify B mod 523 and the branch; Euler's injective board fixes e modulo 174. Put e=e₀+174j. The cell mod 523² stays pinned, and U^174≡(1,163·523²) mod 523³ makes its first live digit an affine function of j mod 523 with unit slope (its coefficient is a unit times XY). As 174 is invertible modulo 523, B mod 3137 specifies that digit exactly and all digits occur.

A concrete zero-to-zero continuation on both branches is:
`
 critical 29 cell B ≡ 33 (mod 41)
 + zero first normalized square digit at 29  ⇔ B ≡ 122 (mod 523)
 + zero first live 523 digit                  ⇔ B ≡ 11 (mod 3137).
`
For the last equivalence keep the coarse cell B≡122 mod 523. Its pinned refinement is B≡127211 mod 523², and zero live digit means that same least representative modulo 523³.

## Independence of anchors, not of their fine reads

The anchor primes 41,523,3137 have active exponent periods 7,29,523 after fixing branch and the original rung guards. These are pairwise coprime, so the coarse board is an exact product of 7·29·523=106169 cells on each branch. The first live digit at 7, first square digit at 29 on its critical cell, and first live digit at 523 add no independent choices. The [four-class exponent census](https://github.com/eliottcassidy2000/math/blob/98f8f343610795f6fe5de3d2393cfebdbd0898ee/research/collatz-sharp32-pell-join-exact-logarithmic-count.md) gives equal logarithmic leading weight per product cell conditional on branch. The two branches give the same simultaneous anchor addresses: half the least common multiple of the three orders negates both coordinates at all three anchors. Taking a large representative keeps both actual first meetings.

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
const p=523n,Q=3137n,dd=p*p;const K=92064214136n,A=2n*3n**18n;
const read=(e,m)=>mod((K+A*mul(seed,pw(e,m),m)[0]**2n)*pow(prime,m-m/p-1n,m),m);

function isp(p){for(let d=2n;d*d<=p;d++)if(p%d===0n)return false;return p>1n;}
const M=3138n;assert(isp(Q)&&pw(M,Q**2n).join()==="1,5602682","regular return");
for(const d of [2n,3n,523n])assert(pw(M/d,Q).join()!=="1,0","exact order");
for(let r=3n;r<Q;r+=2n)if((r-1n)%p===0n||(r+1n)%p===0n)assert(!isp(r),"minimality");
let rows=[];
for(const [a,e0] of [[1n,67n],[4n,154n]]){const S=new Set;
 for(let j=0n;j<p;j++){const e=a+6n*j,[x,y]=mul(seed,pw(e,Q),Q);let b=String(label(x,Q));assert(x&&y&&!S.has(b),"injective");S.add(b);}
 rows.push([...S].sort().join());
 assert(label(mul(seed,pw(e0,p),p)[0],p)===122n,"coarse cell");
 let b=read(e0,dd),z=[],out=new Set;assert(b===127211n,"pinned cell");
 for(let j=0n;j<p;j++){const e=e0+174n*j,B=read(e,dd*p);assert(B%dd===b,"fixed base");out.add(String((B-b)/dd));if(B===b)z.push(String(label(mul(seed,pw(e,Q),Q)[0],Q)));}
 assert(out.size===523&&z.join()==="11","zero phase");}
assert(rows[0]===rows[1],"branch equality");output("3137 relay verified.");

```
