# Exact threshold-12 short-factor exclusion through 10^272 with predecessor discard at most seven

This independently extends [Euler's unit-discard gate through 10^240](https://github.com/eliottcassidy2000/math/blob/b530dda41a7cc8054ccd26690d86292c6fa79f7c/research/erdos935-fourth-anchor-all-orders-exact-exclusion-to-10e240.md). For 2≤W≤10^68, no exact remainder-eight anchor W⁴ has a threshold-12 predecessor W⁴−1 with singleton retained menu {1} or {5} and total discarded factor at most seven. It follows that the four previously locally admissible orders have no such starts with anchor at most 10^272, even under this relaxation at the predecessor. The test deliberately does not constrain the third site, or the predecessor's 2-adic valuation. It does not extend the unit-discard placement classification to other orders.

## Coverage proof

The exact anchor has the form W⁴=(u³ b⁵)⁴, so each valuation in W is either a multiple of three or at least five and 2 modulo three. Testing just the displayed small primes is necessary, not sufficient.

Write the odd parts of W−1 and W+1 as d_- h_- and d_+ h_+. An odd prime in either linear factor appears in neither of the other factors of W⁴−1. Thus the odd discarded parts d_- and d_+ have product at most seven, so each is in {1,3,5,7}. The retained h values belong to the odd a^12 b^(12+s) bank for the specified s, with b squarefree. If W is even, W−1 is already odd. Otherwise one of the two linear factors has valuation exactly one at 2. Consequently W is among h+1, 2h+1, 2h−1 for h equal to one of the d-multiplied bank entries. At each read we test the small-prime anchor and both bank memberships with the joint discard budget.

The remainder-one bank has 906,859 entries and yields 9,482,399 in-range reads (including repeated reads); 2,973,770 pass the anchor filter. The remainder-five bank has 405,343 entries and yields 4,255,810 reads; 1,274,056 pass the anchor filter. Neither bank has a read passing the joint membership check.

## BigInt replay

```js
const Y=10n**68n, factors=[1n,3n,5n,7n];
const odd=x=>{while((x&1n)===0n)x>>=1n;return x};
const anchor=w=>{
  for(const p of [2n,3n,5n,7n,11n,13n,17n,19n,23n,29n,31n]){
    if(w%p)continue;
    let n=w,e=0;
    while(n%p===0n){n/=p;e++}
    if(e%3!==0&&(e<5||e%3!==2))return false;
  }
  return true;
};
for(const s of [1,5]){
  const v=12n+BigInt(s), S=new Set();
  let maxb=1;
  while(BigInt(maxb+2)**v<=Y+1n)maxb+=2;
  const sf=new Uint8Array(maxb+1).fill(1);
  for(let p=3;p*p<=maxb;p+=2)
    for(let j=p*p;j<=maxb;j+=p*p)sf[j]=0;
  for(let b=1;b<=maxb;b+=2)if(sf[b]){
    const c=BigInt(b)**v;
    for(let a=1n;;a+=2n){
      const n=c*a**12n;
      if(n>Y+1n)break;
      S.add(n);
    }
  }
  let reads=0, passed=0;
  const witness=new Set();
  function check(w){
    if(w<2n||w>Y)return;
    reads++;
    if(!anchor(w))return;
    passed++;
    const x=odd(w-1n),y=odd(w+1n);
    for(const i of factors)if(x%i===0n&&S.has(x/i))
      for(const j of factors)if(i*j<=7n&&y%j===0n&&S.has(y/j)){
        witness.add(w);return;
      }
  }
  for(const n of S)for(const d of factors){
    const h=n*d;
    check(h+1n);check(2n*h+1n);check(2n*h-1n);
  }
  console.log(s,S.size,reads,passed,[...witness]);
  if(witness.size)throw Error("unexpected witness");
}
```
