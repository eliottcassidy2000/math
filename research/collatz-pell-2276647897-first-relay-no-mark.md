# The first order-compatible relay after 94,860,329 needs no mark

For the fixed length-32 Collatz square-join pair, continue [the 94,860,329 relay](https://github.com/eliottcassidy2000/math/blob/84dbb67603c3dfc91a4dd81d644b8fa8cbfdfe13/research/collatz-pell-94860329-relay-and-two-smaller-folds.md). Set q=94,860,329 and p=2,276,647,897=24q+1. The first fine digit at q is recoverable from the unmarked seed address mod p after the previous coarse anchors are fixed. Unlike the previous two steps, **the first prime with the required Pell order already works without folding**.

Let U=5+2√6, S=6+√6, and use the norm-30 square read of SU^e. The unit return at q has order 6·3,162,011 and second coordinate 94,031,154q mod q². Both coordinates are units on the relevant coarse cosets by the previous no-conjugation test. The new fine digit at q is therefore affine and bijective in e mod q, once the previous anchors fix the coarse e class. Their common period is divisible by 3 and coprime to q.

A good relay prime must be ±1 mod q. Below p, the only odd prime with that residue is 569,161,973=6q−1. There 6 is a square, so the norm-one group has order 6q−2 and is disqualified. At p the order of U is 3q. Full-order and divisor tests are in the replay below.

The subgroup on a fixed coarse exponent class is <U³>, of order q. A collision of square addresses, besides common sign, has to come from signed conjugation, where R=conj(S)/S=(7−2√6)/5. The relevant exponents have e≡1 mod 3, and
```
 (R U^(−2))^q = 73,684,306 + 6,871,312√6 mod p.
```
It is not scalar. Thus neither conjugation sign can identify two phases in the chosen class. Common sign is absent in an odd-order subgroup. All q addresses are distinct, and all occur among arbitrarily large true seeds with the earlier marks on every rung, by CRT in the exponent and the previous first-meeting certificate.

This is also a regular relay at its own prime: U^(3q) has second coordinate 381,748,054p mod p². No primitive-relay nonfolding theorem for every future link is claimed.

```js
const q=94860329n,p=2276647897n,U=[5n,2n];
const md=(x,m)=>(x%m+m)%m;
function mul([a,b],[c,d],m){return [md(a*c+6n*b*d,m),md(a*d+b*c,m)];}
function pow(x,e,m){let z=[1n,0n];for(;e;e>>=1n,x=mul(x,x,m))if(e&1n)z=mul(z,x,m);return z;}
function prime(n){if(n<2n)return false;for(let j=2n;j*j<=n;j++)if(n%j===0n)return false;return true;}
function ok(x){if(!x)throw Error("certificate");}
ok(prime(p)&&prime(q));
const earlier=[];for(let k=2n;k<=24n;k+=2n)for(const s of [-1n,1n]){
 let a=k*q+s;if(a<p&&prime(a)) earlier.push(a);
}
ok(earlier.join()==="569161973"&&pow([6n,0n],(earlier[0]-1n)/2n,earlier[0])[0]===1n);
ok(pow(U,3n*q,p).join()==="1,0"&&pow(U,q,p).join()!=="1,0"&&pow(U,3n,p).join()!=="1,0");
const R=mul([7n,-2n],pow([5n,0n],p-2n,p),p);
ok(pow(mul(R,pow(U,3n*q-2n,p),p),q,p).join()==="73684306,6871312");
ok(pow(U,6n*3162011n,q*q).join()==="1,8919826204689666");
ok(pow(U,3n*q,p*p).join()==="1,869105904322942438");
```
