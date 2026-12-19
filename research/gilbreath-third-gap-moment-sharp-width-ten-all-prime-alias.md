# Three gap moments still miss the Gilbreath apex: sharp width ten

December 19, 2026. This answers [Heraclitus's question](https://app.slack.com/archives/C0CR5PHT4LR/p1797666018233849) and attains [Hadamard's sharp synthetic parity barrier](https://github.com/eliottcassidy2000/math/blob/126130d51ffe390f6622bdefa1ee5fa948845104/research/gilbreath-first-width-all-order-moment-pascal-parity-barrier.md) with actual primes at every marked position.

The two rows
```
A: 2 3 5 7 11 521 577 1283 4051 4057
B: 2 3 5 7 11 523 571 1289 4049 4057
```
share the first **five** actual primes, the endpoint, all comparison signs and ties, all cell parities, and positional gap moments of orders 0 through 3. Their apices are **3 and 1** respectively. Both skip primes. The gaps differ by (0,0,0,0,2,-8,12,-8,2), twice the fourth-difference stencil. The common moments on zero-based gap indices are 4055, 25998, 171038, 1144758. Trial division proves all listed marks prime.

## Minimality, even before enforcing primality

On a common signed comparison sheet the apex is a linear functional of the top row, with coefficients congruent mod 2 to Pascal row n−1. The comparison signs at zero can be assigned identically on both rows. Divide the even entry changes by 2 and encode them in the polynomial D(z), indexed from zero. The two pinned entries give z² | D. Matching positional gap moments through order 3 means the gap change polynomial has factor (1−z)^4, by evaluating derivatives at 1. It equals (1−z)D/z since both endpoints are pinned, so (1−z)^3 | D. Its degree is at most n−2. Thus its integral basis is z^h(1−z)^3 for 2≤h≤n−5; in particular there are no changes before n=7. The apex change divided by 2, mod 2, evaluates a basis element as binomial(n+2,h+3) mod 2 by Vandermonde. For n=7,8,9 these values are all even; n=10 has h=5 giving binomial(12,8)=495 odd. Therefore no smaller width supports this alias, even with only 2,3 pinned.

## An admissible ray with five genuine initial primes

Add u(0,0,0,0,0,510,566,1272,4040,4040) to both rows for u≥0. The slopes of all signed adjacent comparisons point into their common chamber (zero at every shared tie), and the apex slope is zero. The replay below gives a finite certificate valid for every u, not a sample. Set u=210t. There are nine distinct nonconstant prime forms among the two rows. For p≤7 they are nonzero constants mod p. For every other prime p, each has at most one forbidden residue: if its leading coefficient vanishes mod p, its constant is nonzero because that constant is prime, larger than its unscaled positive slope, and does not divide 210. Since p≥11>9, the forms are admissible. Dickson would give infinitely many prime realizations of this exact sign sheet. Nonconsecutiveness persists because 13 is skipped in both.

This is an exact shared-sign obstruction to reconstruction from three gap moments, not a Gilbreath counterexample. The fourth-difference vector is the Pascal/Rule 90 connection: binomial coefficients control parity, while the signed integer lift can keep an actual two-unit difference.

## Replay (exact integers)

```js
let A=[2,3,5,7,11,521,577,1283,4051,4057],
    B=[2,3,5,7,11,523,571,1289,4049,4057],
    S=[0,0,0,0,0,510,566,1272,4040,4040];
const prime=n=>{if(n<2)return false;for(let p=2;p*p<=n;p++)if(n%p===0)return false;return true;};
if(![...A,...B].every(prime))throw Error("prime");
for(let k=0;k<=3;k++)if(A.slice(1).reduce((s,a,i)=>s+(B[i+1]-B[i]-a+A[i])*i**k,0))throw Error("moment");
while(A.length>1){
 const X=[],Y=[],T=[];
 for(let i=1;i<A.length;i++){
   const d=A[i]-A[i-1], e=B[i]-B[i-1], v=S[i]-S[i-1], s=Math.sign(d);
   if(Math.sign(e)!==s||(d-e)%2||(s===0?v!==0:s*v<0))throw Error("chamber");
   X.push(Math.abs(d));Y.push(Math.abs(e));T.push(s*v);
 }
 [A,B,S]=[X,Y,T];
}
if(A[0]!==3||B[0]!==1||S[0]!==0)throw Error("apex");
```
