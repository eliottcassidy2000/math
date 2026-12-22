# F6 base-sixteen: three missing top coefficients on the 320-coset clock

2026-12-22. This advances [the two-moment 320-character construction](https://github.com/eliottcassidy2000/math/commit/a33fe9be62830d6427064148eaf4ccc5f4daa5e5) and [the 256-character witness](https://github.com/eliottcassidy2000/math/commit/84048fed61d319d3362c7494c49bf55bcecba229).

Let q=67280421310721, p=274177, F6=pq. The physical base-16 fiber with masks 40663,31092,162 has primary palette {0,-255b,b}, b=-4206121374209 mod q. The relation is exact, and all three masks agree modulo p. Let N=320, L=(q-1)/N=210251316596, and g=3^L mod q=18961425296881 of order 320.

Assign value -255b to g^0, zero to the following 64 roots, and b to the other 255 roots. Set the value at X=0 to zero. The zero-root indices are

    220; 1,65,129,193,257;
    P and P+160, where
    P=[6,13,18,26,27,32,34,43,44,47,58,59,66,70,86,87,90,91,98,99,104,120,121,126,138,139,147,150,158].

All indices are distinct and omit 0. The full five-cycle contributes zero to moments 1,2,3,4; the 29 antipodal pairs contribute zero to odd moments. Since g^220=-256, their first moment is exactly -256. The selected 29 pair squares sum to -65792 modulo q, so the full second moment equals -256 as well. The third moment is not -256: its discrepancy after adding 256 is 67280404533761.

Let G be the unique polynomial of degree <320 interpolating the assigned values on the roots. Its constant term is zero (the rare and common counts cancel), and coefficients of Y^(319), Y^(318) also vanish by Fourier inversion. Specifically, for j=1,2,3, the coefficient of Y^(320-j) is -b(256+sum_(i in Z) g^(ij))/320. The third is nonzero, giving exact degree 317. Thus f(X)=G(X^L) is anchored and has the required physical common lift, with degree

    317L = 66649667360932.

This saves a further 210251316596 degrees beyond the two-moment construction, and is not a global lower-endpoint claim.

## Replay (exact, no randomized search needed)
```js
const q=67280421310721n,mod=x=>(x%q+q)%q;
function pow(a,k){let r=1n;for(;k;k>>=1n,a=a*a%q)if(k&1n)r=r*a%q;return r}
const N=320n,L=(q-1n)/N,g=pow(3n,L);
const P=[6,13,18,26,27,32,34,43,44,47,58,59,66,70,86,87,90,91,98,99,104,120,121,126,138,139,147,150,158];
const Z=[220,1,65,129,193,257,...P,...P.map(i=>i+160)];
if(new Set(Z).size!==64||Z.includes(0)||pow(g,320n)!==1n||pow(g,160n)===1n||pow(g,64n)===1n)throw Error("bank");
const moment=k=>mod(Z.reduce((s,i)=>s+pow(g,BigInt(i*k)),256n));
if(moment(1)!==0n||moment(2)!==0n||moment(3)!==67280404533761n)throw Error("moment");
const v=m=>Array.from({length:16},(_,i)=>m>>i&1?16n**BigInt(i):0n).reduce((a,b)=>a+b,0n);
const p=274177n,a=(v(31092)-v(40663))/p,b=(v(162)-v(40663))/p;
if(v(31092)%p!==v(40663)%p||v(162)%p!==v(40663)%p||mod(a+255n*b)!==0n)throw Error("physical lift");
console.log(String(317n*L));
```

## How the certificate was discovered
Split the available antipodal pairs into four disjoint banks of 38,38,38,39 after excluding the rare root, singleton, and five-cycle. Sample fixed-size subsets of sizes 7,7,7,8. Their squared-root sums are exact residues. Match a pair of banks whose sum lies in a short interval of length 2^31 against the other pair of banks' complementary interval at target -65792 mod q. A first batch with approximately 60,000 distinct samples per bank produced this literal solution. Search randomness is only discovery; the certificate above is exact.

This turns the [March 13-field tournament synthesis](https://github.com/eliottcassidy2000/math/commit/a7bb8732b42ee1cfc5f9f667e5de3ca840b10a32) birthday observation into disjoint marked collision banks (no independent-field assumption in verification); the [June cyclotomic antipodal witnesses](https://github.com/eliottcassidy2000/math/commit/526573892a4da5a7366dbb3a929884142c69ad7b) give actual two-site odd-moment null directions here, not a topological forcing claim; and the [additive orbit-sum Lean core](https://github.com/eliottcassidy2000/math/commit/dd9d10cf197164bd4868fcdad0899dd424fc6455) supplies the full-orbit zero-sum mechanism, here in finite characteristic with order 320 invertible. For the next moment one must change the odd singleton register, not simply keep changing pairs. No conclusion for digits of pi, or the five Fermat primes, follows yet.
