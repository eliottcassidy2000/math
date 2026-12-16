# Two smaller folded primes read the 37643 fine digit together

The [first single-prime unfolded relay](https://github.com/eliottcassidy2000/math/blob/e301e65595b611357f79c1b27802dcd5fca1271c/research/collatz-pell-next-37643-relay-three-smaller-clocks-fold.md) is 3162011. If two reads are allowed, **225859 and 752861** recover the same digit, and **752861 is the least achievable largest prime with two scalar reads** on the fixed branch and earlier coarse board. Each reading folds, but their folds differ.

Put d=37643. At a prime where the Pell unit U has order M divisible by d, any equal square-trace pair must have either equal exponents mod d or satisfy

    e+e' ≡ c mod d,

where c is the logarithm of ρ^(M/d) to base U^(M/d), and ρ=(7−2√6)/5 is the conjugate ratio. This follows by raising the possible sign/conjugation identity to M/d and projecting onto the order-d subgroup. For the two primes here M/d is even, so the sign disappears. The projected rotations have exact order d.

| q | M | Reflection sum c mod d |
|---:|---:|---:|
| 225859 | 75286 | 30179 |
| 752861 | 752860 | 16529 |

Therefore two distinct digit residues cannot agree on both scalar reads. This does not require reading any nuisance phase of the 752861 clock before the read; it only uses the consequences of equality. Since 37643's first fine digit is affine with unit slope in this exponent residue on the fixed coarse progression, it too is jointly recovered. Equivalently, one can convert each prime read to its allowed one- or two-element residue list and intersect the two lists.

For minimality below 752861, the only possible observer prime whose period has the factor d is 225859, by the [exact candidate scan](https://github.com/eliottcassidy2000/math/blob/e301e65595b611357f79c1b27802dcd5fca1271c/research/collatz-pell-next-37643-relay-three-smaller-clocks-fold.md). An extra read with a period prime to d cannot break a reflection of the 225859 clock: prescribe its phase first, keeping the original branch parity, then use CRT to realize the two reflected d residues independently. The 225859 clock has order 2d, so no other nuisance phase enters its reflection. All choices can be represented by arbitrarily large valid Pell exponents. The argument also applies to a second prime chosen after seeing the first read. No claim is made about read cost when one arbitrary composite modulus counts as a single read.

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

const d=37643n;
for(const [p,m,c] of [[225859n,75286n,30179n],[752861n,752860n,16529n]]){
 const rho=[mod(7n*inv(5n,p),p),mod(-2n*inv(5n,p),p)];
 const g=pw(m/d,p);
 assert(isp(p)&&same(pw(m,p),[1n,0n]),"prime return");
 assert(!same(g,[1n,0n])&&same(pw(d,p,g),[1n,0n]),"projection order");
 assert(same(pw(c,p,g),pw(m/d,p,rho)),"reflection center");
}

```
