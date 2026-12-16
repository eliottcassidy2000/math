# 3,162,011 is the first unfolded relay for the 37,643 digit

Continue the [37,643 relay](collatz-pell-37643-unfolded-relay-for-first-3137-digit.md) for the sharp length-32 Pell witness. The new result is that the first live 37,643-adic digit can be read from the seed modulo **3,162,011**. Three smaller primes have a sufficiently long Pell orbit but their square addresses fold on *both actual branches*. On the zero chain, retaining B≡14582 mod 37643, zero for the new digit is exactly **B≡854472 mod 3162011** on either branch.

## The period and the folding test

Use the norm-30 coordinates S=6+√6; write U=5+2√6 and S U^e=X+Y√6. Each seed label is an affine function of X² at the primes in question, with invertible slope. At p=37643 the unit order is 6274 and U^6274=(1,32412p) mod p². Neither coordinate vanishes anywhere on that orbit. After fixing the previous coarse anchors, e has a fixed residue mod H=1998312918=6·7·29·523·3137. Thus e=e₀+Hj, and the first fine p digit is affine in j mod p with nonzero slope.

At a candidate relay prime l let o be the order of U and T=<U^H> (order d=o/gcd(o,H)). The order must be divisible by p to read j mod p, and therefore l≡±1 mod p. In the norm-one group, the equality X(e)²=X(e')² is exactly equality of the two norm-30 points up to common sign and conjugation. The common sign cannot confuse different j mod p because p is odd. The conjugation creates a fold precisely when
```
 (conjugate(S)/S) U^(-2e₀) ∈ T or −T.
```
Here conjugate(S)/S=(7−2√6)/5. To test the union, raise to the d-th power. The result must be 1, or −1 **only when d is odd**. If this test succeeds, the fold acts as j↦c−j in the cyclic j-addresses, so it necessarily merges distinct addresses mod p. If it fails, all X² coincidences preserve that digit. This gives a minimality test without enumerating the long individual orbits.

The qualifying orders up to the winner are:
```
 l         ord(U)   gcd(ord(U),H)    folded cosets e₀
 225859     75286        2            both
 752861    752860        2            both
 2032721  2032722        6            1,4 (the two actual branches)
 3162011   790503       21            none
```
At the winner T has exactly 37643 states, so the read is injective on every fixed coarse phase, not just the two zero-chain examples. The next prime detects the new digit, not the signed branch by itself.

For the explicit zero chain, the prior coarse conditions give e₀=487599397 or 1486755856 mod H. Their 37643-adic zero occurs at j=16760 or 35581 respectively; both new labels are 854472 mod 3162011.

## Exact replay

```js
const mod=(x,p)=>(x%p+p)%p;
const mul=(a,b,p)=>[mod(a[0]*b[0]+6n*a[1]*b[1],p),mod(a[0]*b[1]+a[1]*b[0],p)];
const unit=[5n,2n],seed=[6n,1n],N=1396758314638357n;
function pw(n,p){let b=unit,a=[1n,0n];for(;n;n>>=1n,b=mul(b,b,p))if(n&1n)a=mul(a,b,p);return a;}
function pow(a,n,p){let b=1n;for(;n;n>>=1n,a=a*a%p)if(n&1n)b=b*a%p;return b;}
function inv(a,p){return pow(mod(a,p),p-2n,p);}

const Q=37643n,H=1998312918n, relay=3162011n;
function fs(n){let a=[];for(let j=2n;j*j<=n;j++)if(n%j===0n){a.push(j);while(n%j===0n)n/=j;}if(n>1n)a.push(n);return a;}
function gcd(a,b){return b?gcd(b,a%b):a;}
function exp(x,n,p){let a=[1n,0n];for(;n;n>>=1n,x=mul(x,x,p))if(n&1n)a=mul(a,x,p);return a;}
const checks=[];
for(let m=2n;m*Q-1n<=relay;m+=2n)for(const s of [-1n,1n]){
 const p=m*Q+s;if(p>relay||fs(p)[0]!==p)continue;
 let o=pow(6n,(p-1n)/2n,p)===1n?p-1n:p+1n;
 for(const t of fs(o))while(o%t===0n&&pw(o/t,p).join()==="1,0")o/=t;
 if(o%Q)continue;const g=gcd(o,H),d=o/g,rt=[mod(7n*inv(5n,p),p),mod(-2n*inv(5n,p),p)],fold=[];
 for(let a=0n;a<g;a++){
  const [x,y]=exp(mul(rt,pw((o-2n*a%o)%o,p),p),d,p);
  if(!y&&(x===1n||(d%2n===1n&&x===p-1n)))fold.push(String(a));
 }
 checks.push([p,o,g,fold].map(String).join(':'));
}
if(checks.join(';')!=="225859:75286:2:0,1;752861:752860:2:0,1;2032721:2032722:6:1,4;3162011:790503:21:")throw Error(checks);
if(pw(6274n,Q*Q).join()!=="1,1220084916")throw Error("return");
let v=seed;for(let e=0;e<6274;e++){if(!v[0]||!v[1])throw Error("singular coordinate");v=mul(v,unit,Q);}
function label2(x,p){
 const a=14755320499n,c=12460108455n,M=3486784401n,R=2944409909n;
 return mod((9n*a*R+M*(2n*x*x-9n*c))*pow(9n*a,p-p/Q-1n,p),p); 
}
const found=[];
for(const E of [487599397n,1486755856n]){
 let s=mul(seed,pw(E,Q*Q),Q*Q),g=mul(seed,pw(E,relay),relay),z=pw(H,Q*Q),h=pw(H,relay);
 const X=new Set,Y=new Set,T=[];
 for(let j=0n;j<Q;j++){
  const x=label2(s[0],Q*Q);
  const a=14755320499n,c=12460108455n,M=3486784401n,R=2944409909n;
  const t=mod((9n*a*R+M*(2n*g[0]*g[0]-9n*c))*inv(9n*a,relay),relay);
  if(x%Q!==14582n)throw Error("old anchor");X.add(String(x));Y.add(String(t));if(x===14582n)T.push([j,t].join(','));
  s=mul(s,z,Q*Q);g=mul(g,h,relay);
 }
 if(X.size!==37643||Y.size!==37643)throw Error("not injective");
 found.push(T.join());
}
if(found.join(';')!=="16760,854472;35581,854472")throw Error(found);
```
