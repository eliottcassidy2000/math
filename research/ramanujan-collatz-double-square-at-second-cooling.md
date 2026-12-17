# Double square at the second cooling landing: an infinite family of genuine smaller joins

There are infinitely many positive shortcut-Collatz seeds n with four initial odd steps, followed by exactly three halvings, with all these properties:

* The second halving lands at the first y for which n+y is a square.
* y is still above n and is the first genuine meeting point with a smaller seed that is itself a square. That smaller square seed reaches y in **one shortcut** through a different incoming edge.
* The following halving is the first drop below n.

The first witness on the progression is **16783 → 21242 ← 14161=119²**, with 16783+21242=195² and first drop at 10621. The arrow from 16783 represents six shortcuts.

## Simultaneous square conditions

Write n=16m−1 and require m≡9 mod 16. Four odd shortcuts lead to 81m−1, which has exact 2-adic valuation three. The second cooling landing and its alternate odd predecessor are
```
y = (81m−1)/4,     w = (2y−1)/3 = (27m−1)/2.
```
The alternative is integral and odd for m≡9 mod16. The raw-square condition n+y=z² is 145m−5=4z². Requiring w=v² as well reduces both conditions to
```
145 v² − 54 z² = −5,       m = (2v²+1)/27.
```
Unlike the [square-shifted rail](https://github.com/eliottcassidy2000/math/blob/c6a5cd6d8401bda2fe7e3cc96349ef0d1ce48ab1/research/collatz-shifted-square-second-cooling-local-global-veto.md), we do not impose m=u². The square is placed on the alternate **source**, not on the translated start. This is what changes the Pell equation and avoids the previous veto.

Put X=145v and Y=3z. Then X²−870Y²=−725. Start at (X,Y)=(17255,585) and multiply X+Y√870 repeatedly by (59+2√870)^10440. The basic unit has norm 1 and this power is 1 modulo 62640 in the quadratic ring. It therefore preserves v≡119 mod432 and z≡195 mod20880. In particular v² has the prescribed congruence mod 432=27·16, so m remains integral and m≡9 mod16. All coordinates grow strictly; each pair gives a new seed. No primality or shifted-square condition on m is being asserted.

## Ordering and first-hit checks

For all positive m≡9 mod16, w<n<y because n−w=(5m−1)/2 and y−n=(17m+3)/4. But y/2−n=(7−47m)/8<0. The original incoming edge at y is even (from 2y), so the single odd edge from w is fresh. Since its only site before y is w<n, it could not already have met the marked path.

At time i during the initial odd run, n+T^i(n)=(16+2^(4−i)3^i)m−2. For i=1,2 it is 2 mod4; at i=3 it is 5 mod7; at i=4 it is 7 mod8. At the first halving the sum is 3 mod8. None is a square. Thus the second halving is indeed the **first** square mark. The [odd-cooling veto](https://github.com/eliottcassidy2000/math/blob/1879b7075c18679141eacf634d87860b56ae0e6f/research/collatz-shifted-square-third-cooling-live-square-dead-join.md) remains valid: moving the mark across the halving matters. The distinction between first meeting and first drop is as in the [Gilbreath addressed first-hit card](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/fold-right-edge-preimages-and-addressed-bit-audits.md). This proves a family of receipts, not general Collatz descent.

## Replay
```js
const Q=62640n;
function mul([a,b],[c,d],mod=0n){
 let x=a*c+870n*b*d,y=a*d+b*c;
 return mod?[x%mod,y%mod]:[x,y];
}
function pow(a,n){
 let b=[1n,0n];while(n){if(n%2)b=mul(a,b,Q);a=mul(a,a,Q);n=Math.floor(n/2);}return b;
}
const unit=[59n,2n],modUnit=pow(unit,10440);
if(59n**2n-870n*2n**2n!==1n||modUnit[0]!==1n||modUnit[1]!==0n)throw Error("unit");
const [X,Y]=[17255n,585n],v=X/145n,z=Y/3n,m=(2n*v*v+1n)/27n;
const n=16n*m-1n,w=v*v,y=(81n*m-1n)/4n;
const T=x=>x%2n?(3n*x+1n)/2n:x/2n;
const orbit=[n];for(let i=0;i<7;i++)orbit.push(T(orbit.at(-1)));
if(X*X-870n*Y*Y!==-725n||m!==1049n||w!==14161n||
 y!==21242n||n+y!==z*z||T(w)!==y||orbit[6]!==y||
 orbit.slice(1,7).some(x=>x<n)||orbit[7]>=n)throw Error("witness");
```
