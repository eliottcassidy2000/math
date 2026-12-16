# The least prime reading the first 3137 digit is 37643

The [3137 relay](https://github.com/eliottcassidy2000/math/blob/b88a414cf31404ab6503efc4d18482fac82a852a/research/collatz-pell-3137-relays-first-live-523-digit.md) for the actual shared 32/32 Collatz join extends to **37643**. The underlying first meetings and rung constraints are unchanged. This is not a descent theorem.

Write V_e = (6 + √6)(5 + 2√6)^e = X_e + Y_e√6 and U = 5 + 2√6. The address B is an affine unit-slope function of X_e² at all primes used below. Put p = 3137. Fixing the signed branch and B mod p fixes e mod 3138. The identity U^3138 = 1 + 1786p√6 mod p² and the unit coordinates on the allowed phases make the first fine digit affine in the increment j of e = e₀ + 3138j, with nonzero slope mod p. Step L = 6·29·523 = 29·3138 also freezes the earlier coarse 523 phase and has unit slope. The original rung guards have no factor p in their exponent periods, so all p choices occur on every fixed rung.

## A collision criterion

Take a good odd prime q and let H be the subgroup of order p in the norm-one group. In a fixed H-coset VH, equality of the squared first coordinates allows only W = Z, −Z, conjugate(Z), or −conjugate(Z), by equality of the norms. The second cannot occur with both points in the coset since p is odd. One of the latter two involutions preserves the coset precisely when V^p equals plus or minus its conjugate, equivalently when V^p has a zero coordinate. Indeed the kernel of p-th powering on the norm-one group is H. A preserved involution has exactly one fixed point and (p−1)/2 pairs, so the fold has (p+1)/2 addresses. Otherwise all p reads are distinct. This works in the split algebra or the nonsplit field.

At q = 37643, U^p = −1, so the period is 2p. The p-th power of the seed is 4954 + 30534√6 and multiplying by U^e only changes its sign after powering. Thus every phase is fold-free. The step L generates H at q. A smaller good prime must be ±1 mod p since its norm-one group has order q−1 or q+1. The only smaller prime candidates are 12547 and 25097, whose clock orders are 12546 and 25098, neither divisible by p. The exceptional primes 2,3,5 cannot yield p distinct residues.

In the prior zero-chain cell B = 11 mod 3137, the zero first fine digit, i.e. B = 11 mod 3137², selects **B = 14582 mod 37643** on both signed branches. The independent coarse anchor periods after branch and rung are fixed give 7·29·523·3137 = 333052153 cells per branch. Fine reads are linked, not new independent factors.

A control: 56467 has period 18p, yet on the allowed phases e = 1 and 10 mod 18 its cosets fold to just 1569 addresses. Having a period divisible by p is necessary, not sufficient.

The new coarse relay does not by itself resolve the [branch-blind cell](https://github.com/eliottcassidy2000/math/blob/b9917f1092c181c13581267cfef5e7da1ef21f86/research/heraclitus_collatz_pell_523_29_branch_blind_spot_all_precisions.md). Indeed replacing e by e+p negates the vector mod 37643, preserving B, and the two residues of the exponent differ only in parity at fixed e mod p. The two zero-continuation addresses already exhibit this distinction between recovering a digit and recovering a branch.

## Exact replay (JavaScript, BigInt)

```js
const U=[5n,2n],s=[6n,1n],p=3137n,A=14755320499n;
const md=(x,m)=>(x%m+m)%m;
const mul=(a,b,m)=>[md(a[0]*b[0]+6n*a[1]*b[1],m),md(a[0]*b[1]+a[1]*b[0],m)];
function pow(a,n,m){let z=[1n,0n];for(;n;n>>=1n,a=mul(a,a,m))if(n&1n)z=mul(z,a,m);return z;}
function prime(n){if(n<2n)return false;for(let i=2n;i*i<=n;i++)if(n%i===0n)return false;return true;}
const gcd=(a,b)=>b?gcd(b,a%b):a;
function order(q){const n=pow(U,q-1n,q).join()==="1,0"?q-1n:q+1n;let d=n,D=n;for(let f=2n;f<=D;f++){if(D%f)continue;while(D%f===0n)D/=f;while(d%f===0n&&pow(U,d/f,q).join()==="1,0")d/=f;}return d;}
const q=37643n,K=92064214136n,L=6n*29n*523n,p2=p*p;
function scalar(a,n,m){let z=1n;for(;n;n>>=1n,a=a*a%m)if(n&1n)z=z*a%m;return z;}
function B(e,m,r){const X=mul(s,pow(U,e,m),m)[0];return md((K+2n*3n**18n*X*X)*scalar(A,m-m/r-1n,m),m);}
const good=[];
for(const [a,h] of [[1n,67n],[4n,154n]]) {
 let e=h;while(B(e,p,p)!==11n)e+=174n;
 const z=[];for(let j=0n;j<p;j++)if(B(e+L*j,p2,p)===11n)z.push([j,B(e+L*j,q,q)]);
 const S=new Set(), T=new Set();for(let j=0n;j<p;j++){S.add(String(B(e+L*j,q,q)));T.add(String(B(e+L*j,p2,p)));}
 good.push([a,e,z,S.size,T.size]);
}

function ok(a){if(!a)throw Error("certificate failed");}
ok(prime(q)&&order(q)===2n*p&&pow(s,p,q).join()==="4954,30534");
ok(pow(U,3138n,p2).join()==="1,5602682");
for(let k=2n;k<=12n;k+=2n)for(const r of [k*p-1n,k*p+1n])if(r<q&&prime(r))ok(order(r)%p!==0n);
ok(good.map(([a,e,z,s,t])=>[a,e,z,s,t].join()).join(";")==="1,10681,2221,14582,3137,3137;4,56182,652,14582,3137,3137");
const q1=56467n,bad=[];
ok(prime(q1)&&order(q1)===18n*p);
for(let e=0n;e<18n;e++){
 const W=pow(mul(s,pow(U,e,q1),q1),p,q1);
 if(!W[0]||!W[1])bad.push(e);
}
ok(bad.join()==="1,10");
for(const e of bad){
 const vals=new Set();
 for(let j=0n;j<p;j++)vals.add(String(B(e+18n*j,q1,q1)));
 ok(vals.size===1569);
}

console.log("Least relay, both zero continuations and folded comparator verified.");
```
