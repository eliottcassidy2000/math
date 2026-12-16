# A hidden 7-adic digit controls the 29/41 Pell board

[Euler found a seven-phase lock at 29 and 41 after fixing parity](https://github.com/eliottcassidy2000/math/blob/f49224d12705192af0ac3dec15fea8ed0a48ca9a/research/collatz-sharp32-pell-clock-branch-and-shared-seven-phase.md). That phase can be read directly from the **first varying 7-adic seed digit**. The depth of the read depends on the signed branch:

- Even exponent: exactly the 7-adic class B≡33 mod 49 occurs, with every further lift. The next digit (B−33)/49 mod 7 gives the shared seven-phase clock.
- Odd exponent: exactly the class B≡107 mod 343 occurs, with every further lift. The next digit (B−107)/343 mod 7 gives that clock.

Here “exactly” is conditional on the exponent branch and the two fixed sharp tapes; every residue in the indicated cylinder at every finite depth occurs on every rung k≥7. In particular adding the first varying 7-adic digit does **not** multiply Euler's 14-cell four-prime board by seven: it is already the phase behind the 29/41 columns.

| First varying digit | even: B mod 29 | even: B mod 41 | odd: B mod 29 | odd: B mod 41 |
|---:|---:|---:|---:|---:|
| 0 | 1 | 31 | 23 | 26 |
| 1 | 4 | 6 | 23 | 6 |
| 2 | 12 | 33 | 27 | 39 |
| 3 | 4 | 26 | 26 | 24 |
| 4 | 1 | 24 | 15 | 33 |
| 5 | 0 | 3 | 26 | 31 |
| 6 | 0 | 39 | 27 | 3 |

## Why the 7-adic read is delayed

Use X+Y√6=(6+√6)U^e, U=5+2√6, with seed B=(K+2·3^18 X²)/P as in the [Pell and phase replay](https://github.com/eliottcassidy2000/math/blob/8b9d5de7a4a249d0a22009775d317ae6d3b6a298/research/collatz-sharp-square-pell-survivor-seams-19-41-641.md), K=92064214136 and P=14755320499. The allowed exponents are 0 or 5 mod 8 by branch, and 1 mod 3. The unit U^8 is already the identity modulo **49**, not just modulo 7; modulo 7⁴ its second entry is 882, of valuation 2. Its first entry minus 1 begins at twice that valuation by norm one. A factor 7 in the exponent step adds one further 7-adic digit. The fixed-rung period T_k has no factor of 7.

The even branch has X,Y units at 7, so the first changing digit of X² is at depth 2. The odd branch has Y a unit and X≡7 mod 49: X is pinned at valuation 1, not at zero. The first changing digit of X² is therefore at depth 3. The binomial expansion shows each subsequent exponent digit is a unit change in the corresponding seed digit. This proves both exact cylinders and their full lift. On each branch the first varying digit specifies (e−e₀)/8 mod 7 up to an invertible affine transformation. Together with e≡1 mod 3 and the fixed e mod 8, it fixes e mod 168, enough for both the 29 and 41 periods. Conversely B mod 41 recovers that digit by the table.

## At 29 the critical read is genuinely quadratic

The phase U^28 has second entry 435 modulo 29², of valuation 1. For each exponent parity there is a unique critical among its seven phases, and in both cases it is the one with B≡33 mod 41. The even phase has e≡12 mod 28, X≡0 mod 29 and Y a unit. Hence it allows precisely the fine residues of
`
        B = K/P + (2·3^18/P)·29² w²,       w∈Z_29.
`
The odd phase has e≡5 mod 28, Y≡0 mod 29 and X a unit. By X²−6Y²=30 its fine residues are
`
        B = (K+60·3^18)/P + (12·3^18/P)·29² w²,  w∈Z_29.
`
The vanishing coordinate at 29 traverses all of 29 Z_29, unlike the pinned nonzero coordinate at 7. This follows from the same binomial slope test on the unit coordinate; imposing the 41 phase does not remove any higher 29 digit. Modulo 29^a with a≥2, after subtracting the center and dividing by its unit coefficient and 29², the outcomes have the genuine square distribution modulo 29^(a−2). For a nonzero square of valuation 2j that gives weight 2·29^j / 29^(a−2), while zero takes weight 29^(−ceil((a−2)/2)). These are conditional phase weights, also the weights in the logged height census on a fixed rung. The sharply distinct behaviors are a delayed **linear** read at 7 and a true square fold at 29.

Both calculations preserve the original seed and the exact two first meetings. They assert neither a new meeting at the modular seam nor global Collatz descent.

```js
const output=console.log;
const mod=(x,p)=>(x%p+p)%p;
const mul=(a,b,p)=>[mod(a[0]*b[0]+6n*a[1]*b[1],p),mod(a[0]*b[1]+a[1]*b[0],p)];
const unit=[5n,2n],seed=[6n,1n],N=1396758314638357n;
function pw(n,p){let b=unit,a=[1n,0n];for(;n;n>>=1n,b=mul(b,b,p))if(n&1n)a=mul(a,b,p);return a;}
function pow(a,n,p){let b=1n;for(;n;n>>=1n,a=a*a%p)if(n&1n)b=b*a%p;return b;}
function inv(a,p){let x=mod(a,p),m=p,s=1n,t=0n;while(m){let q=x/m;[x,m]=[m,x%m];[s,t]=[t,s-q*t];}if(x!==1n)throw Error('unit');return mod(s,p);}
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

function rep(a,b,m,p){return mul(seed,pw(a+b*m,p),p)}
for(const [e,c,prec] of [[0n,33n,2n],[5n,107n,3n]]){
 const p=7n,modu=p**prec,B=label(rep(e,0n,8n,modu)[0],modu);assert(B===c,"7 cell");
 let R=new Set;for(let j=0n;j<7n;j++)R.add(label(rep(e,j,8n,modu*p)[0],modu*p).toString());
 assert(R.size===7&&[...R].every(r=>BigInt(r)%modu===c),"7 digit lift");
}
assert(pw(8n,7n**4n).join()==="1,882","7 delayed period");
assert(pw(28n,29n**2n).join()==="1,435","29 regular phase");
for(const [e,w,z0] of [[40n,0,12n],[61n,1,15n]]){
 const p=29n;const XY=mul(seed,pw(e,p),p);
 assert(XY[w]===0n&&XY[1-w]!==0n&&label(XY[0],p)===z0,"29 critical");
 assert(label(mul(seed,pw(e,41n),41n)[0],41n)===33n,"41 selector");
}
output("Verified both delayed 7-adic cells and both 29-adic centers.");
for(const [e0,C,b,w] of [[0n,33n,2n,[[0,1,31],[1,4,6],[2,12,33],[3,4,26],[4,1,24],[5,0,3],[6,0,39]]],
 [5n,107n,3n,[[0,23,26],[1,23,6],[2,27,39],[3,26,24],[4,15,33],[5,26,31],[6,27,3]]]]){
 let got=[];for(let t=0n;t<21n;t++){let e=e0+8n*t;if(e%3n!==1n)continue;let m=7n**(b+1n);
 let r=(label(mul(seed,pw(e,m),m)[0],m)-C)/(7n**b);
 got.push([Number(r),Number(label(mul(seed,pw(e,29n),29n)[0],29n)),Number(label(mul(seed,pw(e,41n),41n)[0],41n))]);}
 assert(JSON.stringify(got.sort((a,b)=>a[0]-b[0]))===JSON.stringify(w),"cross-digit table");
}
```
