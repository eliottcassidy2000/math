# 37643 is the least relay for the first fine 3137 digit

Continuing the [3137 relay](https://github.com/eliottcassidy2000/math/blob/b88a414cf31404ab6503efc4d18482fac82a852a/research/collatz-pell-3137-relays-first-live-523-digit.md), the least prime reading its first fine digit is **37643**. The new relay does not fold any two addresses: its full square trace distinguishes exponent classes modulo 3137 without needing a branch label of its own.

Use norm-30 coordinates α=(6+√6)U^e with U=5+2√6, and B the same unit-slope affine function of X² as in the previous relay. A necessary condition is that the observing prime's U-order contain a factor 3137: otherwise simultaneous exponent reduction leaves that fine digit free. Away from the bad primes the norm-one group has order q±1. Below 37643 the only prime candidates are 12547 and 25097; their unit returns after 12546 and 25098 respectively, neither divisible by 3137. At 37643 the order is exactly 6274, since U^3137=−1 and U²≠1.

## Why the scalar does not fold

In the quadratic field modulo 37643, conjugation is denoted by a bar. Equal X² for two norm-30 states implies α'∈{α,−α,bar α,−bar α}: first choose the sign of the trace, then use the two roots of its trace-and-norm quadratic. The first two alternatives identify exponents only modulo 3137. The last two would require the ratio ρ=(6−√6)/(6+√6)=(7−2√6)/5 to lie in the U subgroup, since −1 is already in it. But ρ^6274=(18821,25195)≠1. Thus the 3137 square readings are injective, and both signed branches use the same set. Further the new prime is itself regular: U^6274=(1,32412·37643) mod 37643².

## How to read a fine digit

Fix the coarse 3137 cell and its signed branch, hence e=e₀+3138j. The first fine 3137 digit of B varies affinely and with nonzero slope in j mod 3137, using U^3138=(1,1786·3137) mod 3137² and the two unit coordinates from the previous relay. Since 3138≡1 mod 3137, B mod 37643 determines j mod 3137 and therefore the digit.

On the two continuations of the prior zero chain (B≡122 mod 523 and B≡11 mod 3137), the two base exponents in [0,3138) are 1267 and 2836. Their base residues B mod 3137² are 690151 and 9624327, and both have digit slope 2559. The zero fine digit occurs at j=1672 or 103 respectively, in either case selecting **B≡14582 mod 37643**. Thus a fine reading of the previous clock and a coarse reading of this one have the same information once the coarse phase is fixed. The four coarse anchors now give 7·29·523·3137=333052153 cells per branch: the active periods are pairwise coprime and the original rung guard has no factor 3137. This remains the verified Pell family, not a statement about all Collatz seeds.

```js
const mod=(x,p)=>(x%p+p)%p;
const ul=[5n,2n], s=[6n,1n];
const mul=(a,b,p)=>[mod(a[0]*b[0]+6n*a[1]*b[1],p),mod(a[0]*b[1]+a[1]*b[0],p)];
function pw(e,p,b=ul){let r=[1n,0n];while(e){if(e&1n)r=mul(r,b,p);b=mul(b,b,p);e>>=1n}return r}
function inv(a,p){let [x,y,u,v]=[a,p,1n,0n];while(y){let t=x/y;[x,y,u,v]=[y,x%y,v,u-t*v]}if(x!==1n)throw Error('bad gcd '+x);return mod(u,p)}
function state(e,p){return mul(s,pw(e,p),p)}
const h=3n**21n,G=2n**32n+h,C=34809077711n;
function label(x,p){return mod(2n*(x*x*h+9n*(C+7n*G))*inv(27n*G,p),p)}
const p=3137n,q=37643n;
const assert=(a,m)=>{if(!a)throw Error(m)};
function isp(p){for(let d=2n;d*d<=p;d++)if(p%d===0n)return false;return p>1n}
function same(a,b){return a.join()==b.join()}

for(let r=3n;r<=q;r+=2n)if((r-1n)%p===0n||(r+1n)%p===0n)
 if(isp(r))assert([12547n,25097n,q].includes(r),"candidate census");
for(const [r,d] of [[12547n,12546n],[25097n,25098n]]){
 assert(isp(r)&&d%p!==0n&&same(pw(d,r),[1n,0n]),"earlier prime misses relay");}
assert(isp(q)&&same(pw(p,q),[q-1n,0n])&&!same(pw(2n,q),[1n,0n]),"order");
const rho=[mod(7n*inv(5n,q),q),mod(-2n*inv(5n,q),q)];
assert(same(pw(2n*p,q,rho),[18821n,25195n]),"no conjugate overlap");
assert(same(pw(2n*p,q*q),[1n,32412n*q]),"regular return");
assert(same(pw(3138n,p*p),[1n,1786n*p]),"first fine digit");
for(const [e,b,j0] of [[1267n,690151n,1672n],[2836n,9624327n,103n]]){
 assert(label(state(e,p*p)[0],p*p)===b&&b%p===11n,"coarse anchor");
 assert(mod((label(state(e+3138n,p*p)[0],p*p)-b)/p,p)===2559n,"slope");
 assert(label(state(e+3138n*j0,p*p)[0],p*p)===11n,"zero digit");
 assert(label(state(e+3138n*j0,q)[0],q)===14582n,"zero relay");
}

```
