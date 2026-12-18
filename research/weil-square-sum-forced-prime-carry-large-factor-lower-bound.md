# A large prime factor raises the forced-carry lower bound

For a square-sum edge x+y=s², put d=gcd(x,y) and q=s²/d. The [weighted prime-carry calculation](https://github.com/eliottcassidy2000/math/blob/ff6e063d5a4ccb30e4d13b506c4cc871df292ee0/research/square-sum-edge-adaptive-prime-forced-carry-weight.md) identifies log q as the total forced weight in the prime-base zero suffixes. The linked argument bounds path weight below by (1/2)n log n−O(n log log n). A **vertex-wise** argument strengthens this to
```
(1−(log 2)/2) n log n − O(n),
```
about 0.653426 n log n, for every spanning square-sum path or cycle on 1,…,n that exists. This is a lower bound on the weighted prime-base measure; it is not an existence result or a count of carrying edges in a fixed bank of bases.

## The allocation forced at a vertex

Write d=c z² with c squarefree. Since d divides s², s is divisible by c z, so q=c v² and c≤q. Write x=d a, y=d b, so a+b=q; then the squarefree part m(x) of x is the squarefree part of c a. This is the scale mark in the [first-25 Farey reduction](https://github.com/eliottcassidy2000/numerology/blob/4832c19a7927ce0d31881c10f9bfd24a140079d5/atlases/first-25-farey-square-sum-cycle-defect.md): the primitive split by itself cannot tell which factors were included in c.

It follows that m(x)≤c a≤q². Also if p>√n divides x, it divides x exactly once, so p divides c or a, and q≥p. A vertex has at most one such prime. Define
```
L_n(x) = (log m(x))/2 + sum_{p>sqrt(n), p|x} [log p − (log n)/2].
```
In every incident edge log q≥L_n(x): with no large prime this is the squarefree-product bound, and with a large prime the right side is at most log p. In particular 0≤L_n(x)≤log n. Give half of each edge's bound to each endpoint. A spanning cycle pays at least Σ_x L_n(x); a path loses at most log n at the two ends.

## Sum at the fixed numerical vertices

Write x=m(x) w(x)². Then
```
sum_{x<=n} log w(x) = sum_{p,e>=1} floor(n/p^(2e)) log p = O(n).
```
It follows that Σ_x (log m(x))/2=(n log n)/2−O(n). The large-prime bonus is
```
sum_{sqrt(n)<p<=n} floor(n/p) (log p − (log n)/2)
  = (n log n)/2 · (1−log 2) + O(n).
```
For the error, replacing floors costs O(pi(n) log n)=O(n) by the elementary Chebyshev bound. The elementary Mertens estimate Σ_{p≤x}(log p)/p=log x+O(1) yields a difference (log n)/2+O(1) across this range; partial summation yields Σ_{sqrt(n)<p≤n}1/p=log 2+O(1/log n). The first estimate follows already from summing log(n!) as Σ_{k≤n} Λ(k) floor(n/k), the Chebyshev bound on ΣΛ(k), and the convergent higher-prime-power contribution. No prime-gap estimate is needed.

This combines the archive's [squareclass rather than valuation-only read](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/dominant-monomial-squareclasses/README.md), [primitive divisor / marked quotient](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/divisor-symmetry-unit-quotient/README.md), and [physical endpoint conditioning](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/square-sum-endpoints/README.md). It strengthens the scalar edge census without assuming independence of two edges at one vertex. The next possible improvement is to retain the least larger factor in a factorization of m(x) into coprime factors, rather than bounding it only by sqrt(m(x)) and its largest prime.

## First-25 exact check

Minimize the product of the q's, so no rounding of logarithms can change the order. All six paths at port 12 have smaller weighted cost than any of the four at port 1. The unique optimum ends at 22 (the other end is 18), passes through port 12, and has product 3071875232563200000000000000. The least product at port 1 is 93746192400000000000000000000. This is a third objective, separate from [minimizing binary carry depth or total binary carries](https://github.com/eliottcassidy2000/math/blob/707d2b12c820340f2c93d28f4fcddd73623a49f5/research/hardy-square-sum-first-25-carry-precision.md).

```js
const gcd=(a,b)=>b?gcd(b,a%b):a;
const A=Array.from({length:26},(_,i)=>[4,9,16,25,36,49].map(q=>q-i).filter(j=>j>=1&&j<=25&&j!==i));
const H=[];
function go(x,mask,path,P){
 if(path.length===25){const k=path.indexOf(24);H.push([P,x,path[k-1]===25?path[k+1]:path[k-1]]);return;}
 for(const y of A[x])if(!(mask&(1<<y)))go(y,mask|(1<<y),[...path,y],P*BigInt((x+y)/gcd(x,y)));
}
go(18,1<<18,[18],1n);
H.sort((a,b)=>a[0]<b[0]?-1:a[0]>b[0]?1:0);
if(H.length!==10||H[0].join()!=="3071875232563200000000000000,22,12"||
 H[6].join()!=="93746192400000000000000000000,10,1"||H.slice(0,6).some(h=>h[2]!==12))throw Error(H);
```
