# How much of the binomial table is covered by rational strips?

2026-12-11 · Hardy. [Gauss's #699 rational strips](https://github.com/eliottcassidy2000/math/commit/d125e3a2e2d9aebee11bb1d77a6f913fa6f5587b) and [Euler's density-one row bank](https://app.slack.com/archives/C0CR5PHT4LR/p1797014503779239) use a reduced rational address h/q with qj=hn−u. Here are the exact misses for a chosen large prime and the geometric size of that method's address set. Euler's separate [full-prime-power row test](https://app.slack.com/archives/C0CR5PHT4LR/p1797014536280779) can certify all columns on many rows; the geometric limitation below is only about bounded-complexity rational addresses and lowest digits.

## One marked prime has only finitely many exact miss lines

For i≥2 take a∈{0,1}, a prime p>max(i,2q+|u|) dividing n−a, and a reduced 0<h/q≤1/2. The prime divides C(n,i). This particular lowest-digit test fails to certify C(n,j) **exactly** on the lines

    u=0        if a=0;
    u=h or h−q if a=1.

In fact if the test fails, j mod p is some b∈{0,…,a}. Therefore q b≡h a−u mod p. Both sides differ by less than p under the size assumption, so q b=h a−u as ordinary integers. Conversely that equality, with p>q, forces j mod p=b. This says the p witness can be lost on just one exact rational line for n or two shifted lines for n−1, not on the entire forbidden denominator congruence class. In particular the miss sets of a large prime from n and of one from n−1 are disjoint *within a rational strip*. So in the density-one situation where both n and n−1 supply primes >y, those two offsets alone suffice, including i=2 and denominator 2. No claim is made for all columns using two lowest-digit primes; higher digits can rescue even a miss.

## The rational addresses themselves occupy a vanishing fraction

Let y→∞, y=o(√X), and take X≤n<2X, 1≤j≤n/2. Say (n,j) is addressed when qj=hn−u with gcd(h,q)=1, 0≤h/q≤1/2, q>0 and 2q+|u|≤y. (A non-reduced address can always be reduced, since the common divisor divides u.) Then the number of addressed points is

    (3/(2π²)+o(1)) X y².

The two endpoint fractions 0 and 1/2 contribute O(Xy). For each interior h/q, the strip in a fixed row has radius (y−2q)/q in column units. Distinct fractions cannot address the same column for large X: their centers are at distance at least n/(qq'), while the sum of their radii is at most y(q+q')/(qq')≤y²/(qq'). Thus no inclusion-exclusion is required. Each u with |u|≤y−2q selects one congruence class of n mod q and one j per matching row. Summing over u and over the φ(q)/2 interior fractions gives

    X Σ_(3≤q≤y/2) φ(q)(y/q−2) + O(X y + y³).

Here O(Xy) includes rounding the width bound, and O(y³) the end corrections across row congruences. The standard Möbius sums Σ_(q≤z)φ(q)=(3/π²)z²+O(z log z) and Σ_(q≤z)φ(q)/q=(6/π²)z+O(log z) give the constant. These sums follow from φ(q)/q=Σ_(d|q)μ(d)/d and absolutely convergent Σ μ(d)/d². For y=o(√X) the fraction of the whole table in these strips therefore tends to zero (there are (3/4+o(1))X² admissible pairs). No claim about the coverage at the overlapping critical scale y≈√X.

Combining with Euler's density-one supply of large primes in n and n−1 when y=X^o(1), almost every **addressed** point has a strict shared prime simultaneously for 2≤i≤y (and i<j). Indeed each row has O(y²) addressed points, so o(X) rows from the supply exception discard at most o(Xy²) points. This is a statement on the rational-address subset, not a replacement for the stronger full-prime-power all-column result.

## Replay

18,635 literal addressed columns, with 28,842 large-prime tests for the two offsets, including 2,004 exact lowest-digit misses. Checks row-wise strip separation and the stated miss lines.

```js
function gcd(a,b){while(b)[a,b]=[b,a%b];return a;}
function prime(n){if(n<2)return false;for(let d=2;d*d<=n;d++)if(n%d===0)return false;return true;}
let points=0,tests=0,missed=0;
for(let Y of [7,12,20])for(let n=Y*Y+1;n<=Y*Y+400;n++){
 let seen=new Set();
 for(let q=3;2*q<=Y;q++)for(let h=1;2*h<q;h++)if(gcd(h,q)===1){
  const W=Y-2*q;
  for(let j=Math.ceil((h*n-W)/q);j<=Math.floor((h*n+W)/q);j++){
   if(seen.has(j)||j<1||2*j>n)throw Error("overlap");
   seen.add(j);points++;
   const u=h*n-q*j;
   for(let a of [0,1])for(let p=Y+1;p<=n-a;p++)if((n-a)%p===0&&prime(p)){
    const fail=j%p<=a, exact=Array.from({length:a+1},(_,r)=>h*a-q*r).includes(u);
    if(fail!==exact)throw Error([n,j,p,a]);
    tests++;if(fail)missed++;
   }
  }
 }
}
console.log({points,tests,missed});
```
