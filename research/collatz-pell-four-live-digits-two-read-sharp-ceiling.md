# Two raw reads for four Pell digits: the exact prime ceiling

The [one-prime calculation](https://github.com/eliottcassidy2000/math/blob/6949f1758fa9063543bee6d1e71dae93ce4e390a/research/collatz-pell-four-live-digits-sharp-prime-and-branch.md) for the actual length-32 square-join seeds needs a prime above 23 quintillion to read four live digits and the branch. With **two fixed, unshifted raw seed reads**, the exact smallest possible largest prime is instead **66,149,270,119**, whether or not the branch is supplied. Moreover the smallest possible companion at that ceiling is **6,848,993,279**.

Retain the critical 41 and central 523 coarse marks of the one-prime setup. The targets are e mod 523, 3137, 37643 and 3162011, independently realizable on each fixed rung and branch. Use the same norm-30 point S U^e, S=6+√6, U=5+2√6. At good primes the raw B address is an affine function of the square of its first coordinate with unit slope.

## Necessity of the ceiling and of its companion

The unit orders of the two readers must together contain all four target prime factors. Otherwise advance e by the least common multiple of both orders and the guarded exponent period: the two reads stay fixed but an omitted digit changes. The excluded primes 2,3,5 and the slope-denominator prime P can be handled on the fixed branch by increasing the corresponding primary precision of the return; none introduces a missing target factor. In particular at P use the order dividing P−1, and lift to P² before dividing the affine formula by P.

At least one of two readers must contain two or more target factors, and the order bearing 3162011 must itself bear another factor unless the companion bears all three others. That last alternative needs prime at least 2·523·3137·37643−1=123,518,051,185, already above the claimed ceiling. Through the claimed ceiling there are no primes of the form even multiples of 3162011·3137 or 3162011·37643 plus or minus one. The only primes of the corresponding form for 3162011·523 are
```
3307463507, 16537317529, 56226879601, 66149270119.
```
The first three have the wrong split sign in their norm-one group order. The last has order 13229854024=8·3162011·523. Therefore two reads below it are impossible. At the ceiling the companion must bear both 3137 and 37643. Through 6848993279 the only successful order candidates are 944688727, 1180860911, and 6848993279. The first folds on the even branch, the second on both. Their reflections really change the desired digit: each acts as x↦c−x on an odd-prime target. They remain collisions after imposing the other reader because that other order is coprime to both target factors and its common factor with the folded order divides the already known coarse period.

## Sufficiency on every rung

With coarse guard H=4872 the branch exponents are 1720 and 4765 modulo H. The first reader 66149270119 has overlap gcd(order,H)=8. The sign shift is 4 mod 8, whereas the branch difference is odd. The signed conjugate-coset tests for both branch sums and the mixed sum are all false. Therefore this one read identifies the branch and its two target digits.

The companion 6848993279 has order 3424496639=29·3137·37643 and overlap 29. Neither branch folds, so once the branch is known it reads the two remaining digits. This proves the claim even on the coarser exponent cylinders and hence on every fixed-rung subset of actual seeds. The ceiling is roughly 354 million times smaller than the one-prime branch-inclusive minimum. This is a relay comparison, not a claim about general Collatz descent.

## Integer replay

```js
const md=(x,p)=>(x%p+p)%p;
const mul=([a,b],[c,d],p)=>[md(a*c+6n*b*d,p),md(a*d+b*c,p)];
function pw(x,e,p){let r=[1n,0n];for(;e;e>>=1n,x=mul(x,x,p))if(e&1n)r=mul(r,x,p);return r;}
const U=[5n,2n],gcd=(a,b)=>b?gcd(b,a%b):a;
function isp(n){if(n<2n)return false;if(n%2n===0n)return n===2n;for(let j=3n;j*j<=n;j+=2n)if(n%j===0n)return false;return true;}
const ps=(d,L)=>{let a=[];for(let k=2n;k*d-1n<=L;k+=2n)for(let s of [-1n,1n]){let p=k*d+s;if(p<=L&&isp(p))a.push(p);}return a;};
const N=p=>p+(pw([6n,0n],(p-1n)/2n,p)[0]===1n?-1n:1n);
const L=66149270119n,Q=3162011n;
function ok(x){if(!x)throw Error("certificate");}
ok(ps(Q*523n,L).join()==="3307463507,16537317529,56226879601,66149270119");
ok(ps(Q*3137n,L).length===0&&ps(Q*37643n,L).length===0);
ok(ps(Q*523n,L).slice(0,3).every(p=>N(p)%(Q*523n)!==0n));
function eligible(p,fs){const n=N(p);return fs.every(f=>n%f===0n&&pw(U,n/f,p).join()!=="1,0");}
ok(eligible(L,[Q,523n]));
ok(ps(3137n*37643n,6848993279n).filter(p=>eligible(p,[3137n,37643n])).join()==="944688727,1180860911,6848993279");
for(const [p,o,factors,w] of [
 [L,13229854024n,[2n,523n,Q],"false,false,false"],
 [944688727n,944688728n,[2n,3137n,37643n],"true,false,false"],
 [1180860911n,590430455n,[5n,3137n,37643n],"true,true,true"],
 [6848993279n,3424496639n,[29n,3137n,37643n],"false,false,false"]]){
 ok(pw(U,o,p).join()==="1,0"&&factors.every(f=>pw(U,o/f,p).join()!=="1,0"));
 const d=gcd(o,4872n),j=o/d,h=j%2n?2n*j:j;
 const R=mul([7n,-2n],pw([5n,0n],p-2n,p),p);
 ok([3440n,9530n,6485n].map(z=>pw(mul(R,pw(U,md(-z,o),p),p),h,p).join()==="1,0").join()===w);
}
```
