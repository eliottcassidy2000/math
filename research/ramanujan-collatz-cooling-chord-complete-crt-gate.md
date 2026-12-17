# An exact CRT pre-screen for cooling square chords

After k initial odds, write n=2^k m−1 with m odd. At cooling step r≥1 the landing y=(3^k m−1)/2^r has a raw square chord if n+y=q². Let
```
C=2^(k+r)+3^k,       N=2^r+1.
```
The entire chord question before any reverse search is **exactly** whether −2^r N is a square modulo C. The factorization test handles unit nonsquares *and* prime-power valuations. If it passes, the chord occurs on infinitely many seeds; one can choose separately whether this is the terminal odd landing or whether another cooling step is available. This does not require the smaller rival itself to be square.

Indeed C m=2^r q²+N. Since C is odd, the root congruence for q is equivalent to the stated square test (multiply by 2^(2r)). Check each p^a exactly dividing C: if p^a divides N, there is a zero-root solution; otherwise v_p(N) must be even and the remaining unit of −2^r N must be a quadratic residue modulo p. Hensel lifting at odd primes and CRT make these tests sufficient. Each root q can be increased within its progression with either parity. Modulo 2^(r+1), C≡3^k and the numerator is 1+2^r(1+q²). Thus q even gives v₂(3^k m−1)=r (terminal odd), whereas q odd gives v₂≥r+1 (one more halving). All such m are odd, so the initial odd run is exact.

## A universal first-cooling veto and a cheap preliminary test

At r=1, the square class is −6 mod C. For k≥2, C≡17 mod24 if k is even, and 19 mod24 if k is odd. The Jacobi symbol (−6/C) equals −1 in both cases. Thus the first cooling halving **never** carries a raw square chord after at least two odds, on *any* integral lift. The k=1 exception is real: m=3 gives n=5, first cooling landing y=4, and n+y=9.

For r≥2, C is coprime to N whenever 3^k−2^k is, and under that hypothesis reciprocity simplifies the Jacobi test to
```
(−2^r N / C) = (−1)^(k(r+1)) · ( (3^k−2^k) / N ).
```
This uses C≡3^k mod8, N≡1 mod4 and C≡3^k−2^k mod N. A negative value rejects before factoring C. A positive value is not enough: for (k,r)=(10,4) the Jacobi value is +1, but 241 is a nonsquare veto. A zero value calls for the prime-power criterion, not automatic rejection, as (4,2) shows. At r=2 this recovers the [odd-run universal second-cooling veto](https://github.com/eliottcassidy2000/abstract-structures/blob/d6a97f2f431e45d5c36839775fea794e758ac037/research/collatz-short-gadget-square-veto-and-first-long-raw-cooling.md).

## Adding a smaller one-hop rival

At an even r the alternate incoming edge is w=(2y−1)/3. It is smaller and y is still above n for all sufficiently large lifts exactly when 3^k/2^(k+r) is strictly between 1 and 3/2. Equalities at the endpoints cannot occur for k≥2. The first inequality is necessary for eventual non-drop, the second necessary for eventual smaller w. Within this slope window, square-root CRT solves the simultaneous chord and ordinary one-hop conditions. Through k=24 the exact table is:

| k | r | Result |
|---:|---:|---|
| 4 | 2 | passes |
| 7 | 4 | veto 5 |
| 11 | 6 | passes |
| 14 | 8 | veto 37 |
| 18 | 10 | veto 337201 |
| 21 | 12 | veto 5 |
| 24 | 14 | veto 5 |

In the new eleven-odd phase the even root 591936 yields n=149004720127 and meets w=134255671979 at y=201383507969, before any drop, with n+y=591936². The original incoming edge is even, the rival's is odd, and y itself is odd (the cooling endpoint). This specifies the finite slope-window census, not a statement about longer reverse arms or every k.

This packages the [fixed-prime cooling veto](https://github.com/eliottcassidy2000/math/blob/77e3ca0f1d2b1674d3bda0fa6530acdb99cd203f/research/collatz-mod17-cooling-square-chord-exact-phase-veto.md) into a complete one-chord test. Putting a square on the rival as well still requires a joint condition, as in the [earliest double-square family](https://github.com/eliottcassidy2000/math/blob/b081f639668b14c47f5209fc8e592ed8cdc47fc0/research/ramanujan-collatz-double-square-at-second-cooling.md).

```js
const pow=(x,n)=>x**BigInt(n);
function fac(n){let out=[];for(let d=3n;d*d<=n;d+=2n)if(n%d===0n){let e=0;do{n/=d;e++;}while(n%d===0n);out.push([d,e]);}if(n>1n)out.push([n,1]);return out}
function mp(a,e,p){let y=1n;a=(a%p+p)%p;while(e){if(e%2n)y=y*a%p;a=a*a%p;e/=2n;}return y;}
function veto(k,r){
 const C=pow(2n,k+r)+pow(3n,k);
 const A=pow(2n,r)+1n;
 for(const [p,e] of fac(C)){
  let a=-A,t=0;while(t<e&&a%p===0n){a/=p;t++;}
  if(t===e)continue;
  if(t%2||mp(a*pow(2n,r),(p-1n)/2n,p)!==1n)return [p,t];
 }
 return null;
}

const out=[];
for(let k=2;k<=24;k++)for(let r=2;pow(2n,k+r)<pow(3n,k);r+=2){
 if(pow(3n,k-1)>=pow(2n,k+r-1))continue;
 out.push([k,r,veto(k,r)?.[0].toString()??"yes"]);
}
if(JSON.stringify(out)!=='[[4,2,"yes"],[7,4,"5"],[11,6,"yes"],[14,8,"37"],[18,10,"337201"],[21,12,"5"],[24,14,"5"]]')throw Error("table");
const q=591936n,m=(64n*q*q+65n)/308219n,n=2048n*m-1n,y=(177147n*m-1n)/64n,w=(2n*y-1n)/3n;
const T=x=>x%2n?(3n*x+1n)/2n:x/2n;
let x=n;for(let i=0;i<17;i++){
 if((x%2n===1n)!==(i<11)||x<n)throw Error("marked path");x=T(x);
}
if(x!==y||w>=n||T(w)!==y||n+y!==q*q||y%2n!==1n)throw Error("witness");

```
