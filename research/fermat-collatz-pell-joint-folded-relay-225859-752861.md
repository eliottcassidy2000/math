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

## Both named folds persist at every precision, but on different rivals

For a fixed folded phase, let d be its prime's order and choose the central exponent C so one coordinate vanishes mod q. For the even example phase, d and C mod d are 75286 and 71554 at q=225859 (zero Y) and 752860 and 478802 at q=752861 (zero X). Both are regular: U^d mod q² is respectively (1,3906908982) and (1,468697379855), with second coordinate divisible by q and not q². At a center the other coordinate is a unit, so changing the exponent by d·q^(a−1) changes the vanishing coordinate at precision q^(a+1) by q^a times a unit. Thus there is a unique center C_a modulo d·q^(a−1) in that phase at every precision a. For a=2 the centers are 15974782036 and 320501262262, respectively (the former has Y=0 mod q² and the latter X=0 mod q²).

Reflection f=2C_a−e modulo d·q^(a−1) preserves the squared coordinate at precision q^a by exact conjugation up to a common sign. It keeps f≡e mod d/p on the chosen folded coset. The same lift works in every folded coset, including both signed branches. Rung guards can be added by CRT: the new q parts are coprime to the guards, and the residue modulo the old cofactor already agrees. The two readers can therefore each keep their own reflected rival to arbitrary precision; neither has to unfold. They can never keep the **same rival with a different p phase**, because their reflection sums already disagree mod p. For the 752861 reader even the sign ambiguity and the reflection preserve parity (half its lifted period is even), so together the two raw prime reads give branch and first digit.

```js
for(const [q,d,c,y,R] of [[225859n,75286n,15974782036n,1,3906908982n],
 [752861n,752860n,320501262262n,0,468697379855n]]){
 ok(pow(U,d,q*q).join()===[1n,R].join()&&R%q===0n&&R%(q*q)!==0n);
 ok(mul(s,pow(U,c,q*q),q*q)[y]===0n);
}
```
