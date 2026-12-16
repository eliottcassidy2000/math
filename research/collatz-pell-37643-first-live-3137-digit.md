# 37643 reads the first fine 3137 digit without a square fold

For the fixed length-32 Collatz joins, [3137 reads the first live 523 digit](https://github.com/eliottcassidy2000/math/blob/b88a414cf31404ab6503efc4d18482fac82a852a/research/collatz-pell-3137-relays-first-live-523-digit.md). The next relay is **37643**. It is the least good prime at which the Pell unit order is divisible by 3137, and its seed read is injective on all 3137 phases in either branch, without checking those phases one by one.

Write Z=(1+√6)U^e=u+v√6, U=5+2√6, and B=(8Jv²+K)/P as in the [signed census](https://github.com/eliottcassidy2000/math/blob/98f8f343610795f6fe5de3d2393cfebdbd0898ee/research/collatz-sharp32-pell-join-exact-logarithmic-count.md). Put q=3137 and p=37643. The norm-one group mod a good prime L has order L±1; hence L must be ±1 mod q. Below p the only prime candidates are 12547 and 25097. At both, the norm-one group order is the *other sign* from the one divisible by q. At p, U has order 2q, with U^q=−1.

## A subgroup test replaces 3137 pairwise comparisons

Equal seed reads mean equal v², and the norm u²−6v²=−5 forces equal u² too. Four points share a read at most: Z, −Z, its conjugate, and minus its conjugate. The sign change U^q=−1 switches exponent parity. Neither conjugation sign can occur in the entire orbit: the quotient of the conjugated initial point by the initial point is R=(-7+2√6)/5, and
```
         R^(2q) = 18821 + 25195√6  mod p.
```
This is not 1, whereas every power of U has (2q)-th power 1. The same applies to −R. Consequently equality of reads in a fixed parity forces equality of exponents mod q. The two parity sets are identical by multiplication by −1. The same test also rules out a zero coordinate, since that would make conjugation agree with one of the two signs inside the orbit.

Fix a branch and a coarse B mod 3137. Its already proved injectivity gives e mod 3138; write e=e₀+3138t. The regular 3137 return expands as U^3138=1+1786·3137√6 mod 3137². Since both coordinates there are units, the first fine digit of B is an invertible affine function of t mod 3137. The address mod 37643 gives e mod 3137, hence this digit. All digits occur: the new exponent modulus has one new prime factor, 3137, coprime to the previous anchor phase factors 7,29,523 and the rung modulus. Thus adjoining this new coarse anchor multiplies the branch-conditional logarithmic phase count by 3137, from 106169 to **333052153**, with equal weights and both genuine joins intact.

On the prior zero-relay cell B≡11 mod 3137, the even exponent representative is 2836 and the odd one is 1267 mod 3138. Their pinned next addresses are 9624327 and 690151 mod 3137² respectively. Asking for that pinned address (return index t=0 mod 3137) selects B≡3863 and B≡6623 mod 37643 respectively.

```js
const md=(x,m)=>(x%m+m)%m;
function mul([a,b],[c,d],m){return [md(a*c+6n*b*d,m),md(a*d+b*c,m)];}
function pw(x,e,m){let r=[1n,0n];for(;e;e>>=1n,x=mul(x,x,m))if(e&1n)r=mul(r,x,m);return r;}
const U=[5n,2n],q=3137n,p=37643n,P=14755320499n,J=3486784401n,K=92064214136n;
function prime(n){if(n<2n)return false;for(let j=2n;j*j<=n;j++)if(n%j===0n)return false;return true;}
function ok(x){if(!x)throw Error("relay");}
ok(prime(q)&&prime(p));
let earlier=[];
for(let L=5n;L<p;L+=2n)if(((L-1n)%q===0n||(L+1n)%q===0n)&&prime(L)){
 let square=pw([6n,0n],(L-1n)/2n,L)[0]===1n;
 ok((L+(square?-1n:1n))%q!==0n);earlier.push(L);
}
ok(earlier.join()==="12547,25097");
ok(pw(U,q,p).join()==="37642,0"&&pw(U,2n*q,p).join()==="1,0"&&pw(U,2n,p).join()!=="1,0");
ok(pw([30113n,7529n],2n*q,p).join()==="18821,25195");
function label(e,M,L){
 const v=mul([1n,1n],pw(U,e,M),M)[1];
 return md((8n*J*v*v+K)*pw([P,0n],M-M/L-1n,M)[0],M);
}
for(const [e,a,b] of [[1267n,690151n,6623n],[2836n,9624327n,3863n]]){
 ok(label(e,q*q,q)===a&&a%q===11n&&label(e,p,p)===b);
}
ok(106169n*q===333052153n);
```

The same subgroup test is a useful classifier for further relays: first exclude the conjugate coset (a single character/order test), then price the shared exponent phase instead of counting the square addresses independently.
