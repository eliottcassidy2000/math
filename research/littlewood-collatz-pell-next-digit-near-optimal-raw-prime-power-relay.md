# One fine raw read nearly halves the next Pell relay cap

For the first fine digit at **q=3162011**, the [sharp worst-case unshifted relay cap](https://github.com/eliottcassidy2000/math/blob/589b9b2f316029b6863e9fceda67c7625c24c986/research/collatz-pell-94860329-relays-first-3162011-digit.md) is **31620109**. There is an almost-everywhere raw protocol well below it: read **B mod 6324023²** and **B mod 12648047**. With the older coarse anchors and a fixed rung and branch, these two reads recover the digit except on exactly
[
\frac{3162010}{6324023·3162011}
]
of the Pell exponent phases (equivalently, the same leading logarithmic fraction of actual seeds of this family). That remaining fraction persists even if every prime below 31620109 is read to an arbitrary finite precision, except that only the coarse digit at the target q is allowed. This is a realization of the [one-mark folding criterion](https://github.com/eliottcassidy2000/math/blob/544a19058e74f002ea1c160e4256b440fdbcd33e/research/collatz-pell-folds-survive-every-raw-depth-one-exponent-mark-breaks.md) by a second *raw* seed read, not a direct read of an exponent or an oriented coordinate.

## Two successive reflection tests

Write (p=6324023, r=12648047, s=6+\sqrt6, U=5+2\sqrt6). The seed address is a unit affine function of the squared first coordinate of (sU^e). Because the norm is 30, equality of reads means the two local points are equal up to signs and conjugation. The unit orders are (q) modulo (p), (qp) modulo (p^2), and (p) modulo (r), all odd. At each of the last two boards the only reflection in the orbit is **negative conjugation** (positive conjugation differs by the excluded common sign). Exact power checks give
[
 sU^{7472350838054}=-\bar s\pmod {p^2},\qquad
 sU^{6288241}=-\bar s\pmod r .
]
Thus if (e,e') agree at the first board but have different (e\bmod q), then their sum must be the reflection center there: it is 275250 modulo (q) and 5417691 modulo (p). At (r), agreement requires either the same exponent modulo (p) or sum 6288241 modulo (p). The latter sum is incompatible. Therefore a different target digit survives exactly when (e\equiv5870857\pmod p), the midpoint of the first lifted reflection, **and** (e\not\equiv137625\pmod q), i.e. the target digit is not its own midpoint. Both phase variables are free on the named coarse anchors and rung. This yields the exact fraction, not an expected random fold rate.

## Why deeper raw reads cannot repair those remaining cases below the cap

The exact prime scan below 31620109 finds exactly one (q)-sensitive prime ((p)) and one (p)-sensitive prime ((r)); sensitivity here means divisibility of the Pell order, not just divisibility of the norm-one group order. At higher precision, a prime's period can acquire only that prime as a new factor. The regular (p)-return gives the full norm-one kernel at every depth; hence the negative reflection lifts uniquely to every (p^a), with the same residues mod (q) and (p) as above for (a\ge2).

For an exponent in the exceptional class, choose its reflected exponent at the maximum queried (p)-precision. Its residue mod (p) is unchanged, and its residue mod (q) differs. Match the original exponent on every other queried period and on the old marks using CRT: the only new shared factor with another prime's order is the single factor (p) at (r), which already agrees. Arbitrarily large representatives retain both actual first meetings and the same rung. Thus perfect recovery below 31620109 is impossible; but the exceptional fraction is only about one in 6.3 million. No direct fine read at the target prime is used.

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

const q=3162011n,p=6324023n,r=12648047n,cap=31620109n;
const check=(b,m)=>{if(!b)throw Error(m)};
function isp(p){for(let d=2n;d*d<=p;d++)if(p%d===0n)return false;return p>1n;}
for(const [d,want] of [[q,p],[p,r]]){
 const A=[];
 for(let k=2n;k*d-1n<cap;k+=2n)for(const l of [k*d-1n,k*d+1n])if(l<cap&&isp(l)){
  const g=pow(6n,(l-1n)/2n,l)===1n?l-1n:l+1n;
  if(g%d===0n&&pw(g/d,l).join()!=="1,0")A.push(l);
 }
 check(A.join()===String(want),"prime candidates");
}
const M=p*p,R=7472350838054n,S=6288241n;
check(isp(p)&&isp(q)&&isp(r),"primes");
check(pw(q,p).join()==="1,0"&&pw(1n,p).join()!=="1,0","order p");
check(pw(p,r).join()==="1,0"&&pw(1n,r).join()!=="1,0","order r");
check(pw(q,M).join()==="1,35265882639385","regularity");
check(mul(seed,pw(R,M),M).join()===[M-6n,1n].join(),"p^2 reflection");
check(mul(seed,pw(S,r),r).join()===[r-6n,1n].join(),"r reflection");
check(R%q===275250n&&R%p===5417691n&&S!==R%p&&2n*5870857n%p===R%p,"centers");
```
