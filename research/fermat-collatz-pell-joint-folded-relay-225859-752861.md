# Two folded Pell reads beat the first unfoldable relay

The [first uniformly faithful single reader](https://github.com/eliottcassidy2000/math/blob/ae96798f61f1e1b701e2b367e8680400b1b23827/research/fermat-collatz-pell-3162011-first-uniform-37643-relay.md) for a 37643 digit is 3162011. But the two smaller readers **225859 and 752861 jointly recover the digit on every coarse cell**, even where both individually fold. No collection with a smaller maximum prime can do this. The underlying coordinates come from the actual 32/32 Collatz Pell family, not a new statement about descent.

Let p=37643 and keep the older coarse addresses fixed, including the mod-7 phase from the 41 clock if desired. Equality of B at a new prime says V_f=±V_e or V_f=±conjugate(V_e). In the first case f=e mod p. In the second, U^(e+f)=±conjugate(s)/s, where s=6+√6. The ambiguity must have e+f=2c mod p for a constant c depending on the reader, not on the coarse coset or sign. To get c, find an exponent where one coordinate vanishes. The exact centers at 225859, 752861 and 2032721 are respectively **33911, 27086, 25368 modulo p**. Distinct centers forbid a common nontrivial ambiguity. This proof even permits the comparison to run across different coarse cosets of the two readers. It identifies the digit, not necessarily the signed branch.

For minimality, the prime scan in the linked proof shows that below 752861 the only prime whose period contains p is 225859. Fix all p-free exponent components in this finite bank (including those of 225859 and the prior guards). The remaining free p phases have a genuine reflection at 225859, while every other read stays constant. Hence a bank bounded by any smaller prime fails. The bound concerns prime-modulus address reads, not arbitrary prime-power reads (which would include the digit's own modulus).

There is also an exact cheap diagnostic for each partly folded read. The bad phases at 752861 are precisely e=2 mod 5, which is **B=53 mod 59** on either branch. The bad phases at 2032721 are precisely e=13 mod 27, or **B=48 mod 107**, on either branch. The diagnosis is not itself a digit read. Combining two distinct reflections avoids the need for either diagnostic.

## Exact replay (JavaScript, BigInt)

```js
const U=[5n,2n],s=[6n,1n],p=37643n,A=14755320499n;
const md=(x,m)=>(x%m+m)%m;
const mul=(a,b,m)=>[md(a[0]*b[0]+6n*a[1]*b[1],m),md(a[0]*b[1]+a[1]*b[0],m)];
function pow(a,n,m){let z=[1n,0n];for(;n;n>>=1n,a=mul(a,a,m))if(n&1n)z=mul(z,a,m);return z;}
function prime(n){if(n<2n)return false;for(let i=2n;i*i<=n;i++)if(n%i===0n)return false;return true;}
const gcd=(a,b)=>b?gcd(b,a%b):a;
function order(q){const n=pow(U,q-1n,q).join()==="1,0"?q-1n:q+1n;let d=n,D=n;for(let f=2n;f<=D;f++){if(D%f)continue;while(D%f===0n)D/=f;while(d%f===0n&&pow(U,d/f,q).join()==="1,0")d/=f;}return d;}
const Q=3162011n,p0=3137n,L=6n*7n*29n*523n*p0,K=92064214136n;
function ok(x){if(!x)throw Error("certificate failed");}
function scalar(a,n,m){let z=1n;for(;n;n>>=1n,a=a*a%m)if(n&1n)z=z*a%m;return z;}
function B(e,r,h=1n){const m=r**h,X=mul(s,pow(U,e,m),m)[0];return md((K+2n*3n**18n*X*X)*scalar(A,m-m/r-1n,m),m);}


function center(q,t,e){
 let V=mul(s,pow(U,e,q),q);const W=pow(U,t,q),found=[];
 for(let i=0n;i<p;i++,V=mul(V,W,q))if(!V[0]||!V[1])found.push(md(e+t*i,p));
 return found.join();
}
ok(center(225859n,2n,0n)==="33911");
ok(center(752861n,20n,2n)==="27086");
ok(center(2032721n,54n,13n)==="25368");
for(const [r,d,k,tag] of [[59n,30n,5n,53n],[107n,54n,27n,48n]]){
 ok(order(r)===d);
 for(let e=1n;e<d;e+=3n)ok((B(e,r)===tag)===(e%k===(k===5n?2n:13n)));
}

console.log("Centers and fold diagnostics verified.");
```
