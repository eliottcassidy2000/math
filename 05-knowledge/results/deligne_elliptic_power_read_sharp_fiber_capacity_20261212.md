# Exact capacity of every single elliptic Frobenius power read

**Result.** For a fixed finite field size q, partition elliptic Frobenius polynomials by their degree-d powered polynomial. This partition depends on d only through gcd(d,24). As q ranges over prime powers, the largest possible class sizes are exactly

| gcd(d,24) | 1 | 2 | 3 | 4 | 6 | 8 | 12 | 24 |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| Sharp maximum | 1 | 2 | 3 | 4 | 6 | 4 | 6 | 6 |

This refines [Lagrange's odd-degree trace fibers](https://github.com/eliottcassidy2000/math/commit/208f5219b637c1b49534979a9d562c39a2d3d3c2) and [Hardy's parallel pairwise all-degree classification](https://github.com/eliottcassidy2000/math/commit/3a73e3761b02fef2bcd453610005736a9c735583) by giving the exact largest ambiguity for every extension degree. It is about polynomials, not curve isomorphisms or companion descent.

## Six integer comparisons suffice

Let T²−aT+q and T²−bT+q have integer Hasse traces. For a≠b, their d-powered polynomials agree iff at least one row applies.

| divisor of d | condition |
|---|---|
| 2 | b = −a |
| 3 | a²+ab+b² = 3q |
| 4 | a²+b² = 4q |
| 6 | a²−ab+b² = 3q |
| 8 | ab=0 and a²+b² = 2q |
| 12 | ab=0 and a²+b² = q |

For necessity, choose roots α,β with α^d=β^d. Their ratio is a root of unity in the compositum of two quadratic fields. An order n with φ(n)≤4 lies in {1,2,3,4,5,6,8,10,12}; the compositum's Galois group has exponent at most two, eliminating 5 and 10. Order 1 would give a=b. For a rotation by angle θ with c=cos θ, rotate either root of the first polynomial and read its trace. The resulting possibilities are exactly b=ca±sin θ·sqrt(4q−a²). Thus the equivalent squared test is a²+b²−2cab=4q(1−c²). For the orders 8 and 12, c=±sqrt(2)/2 or ±sqrt(3)/2; integrality forces ab=0, giving the last two rows. Conversely each row is exactly the trace of a rotation of that order (including repeated real roots). This proves the test in both directions and the claimed gcd dependence.

## Bounding and attaining the largest class

For g=gcd(d,24)∈{1,2,3,4,6}, the g-powered trace is a degree-g polynomial in a, by S₀=2, S₁=a, S_(j+1)=a S_j−q S_(j−1). Each class therefore has at most g elements.

For the remaining g, split normalized roots z=α/sqrt(q) into torsion and nontorsion. A powered read cannot mix the two types. For a nontorsion class, no power of an eigenvalue is real and hence a common read has a nonreal root generating the same imaginary quadratic field as every original root. Every partner can be written as a root of unity times a fixed α in that quadratic field, so the number of partners is at most gcd(d,w) with w∈{2,4,6}. This is at most four at g=8 and six at g=12,24.

For torsion roots, a²/q−2=z²+z^(−2) is an integral rational number of absolute value ≤2. Thus for square q the only torsion traces are 0,±sqrt(q),±2sqrt(q), at most five. For nonsquare integer q at most one of 2q or 3q is square, so at most three traces qualify. At g=8 in the square case, normalized orders of the five candidates are 4,3,6,1,2; raising to the eighth power puts at most three in one class. This proves all upper bounds even before restricting to traces that occur for actual elliptic curves.

For sharpness, q=5 has ordinary traces ±2,±4 in one degree-four class (hence also degree eight). At q=7, the triples {−5,1,4} and {5,−1,−4} agree separately at degree three, and their union is one degree-six class (hence also at 12 and 24). All are actual curves by [Waterhouse's trace criterion, Theorem 4.1](https://archive.numdam.org/articles/10.24033/asens.1183/): the traces satisfy Hasse and are prime to the characteristic. The lower-degree cases follow from these examples or opposite ordinary traces.

For comparison, the impossible-to-resolve bank for the exceptional characteristic-three opposite pair is a **union** of divisibility classes. The cardinality above answers a different question: how many candidates can survive *one* observation? Underlying arithmetic rules can help substantially, but none of these finite polynomial tests constructs a global coefficient object.

## Exact replay

3,085,680 comparisons for all integral Hasse candidates at all 2≤q≤128 and 1≤d≤48. The arithmetic includes non-prime-powers as checks, not new geometry.

```js
const gcd=(a,b)=>b?gcd(b,a%b):a;
function condition(a,b,q,d){
 if(a===b)return true;
 return (d%2===0&&b===-a)
 || (d%3===0&&a*a+a*b+b*b===3*q)
 || (d%4===0&&a*a+b*b===4*q)
 || (d%6===0&&a*a-a*b+b*b===3*q)
 || (d%8===0&&a*b===0&&a*a+b*b===2*q)
 || (d%12===0&&a*b===0&&a*a+b*b===q);
}
let checks=0;
const max={};
for(let q=2;q<=128;q++){
 const J=Math.floor(Math.sqrt(4*q)),A=Array.from({length:2*J+1},(_,j)=>j-J);
 const Q=BigInt(q),S=new Map(A.map(a=>{
  let x=[2n,BigInt(a)];for(let d=2;d<=48;d++)x.push(BigInt(a)*x[d-1]-Q*x[d-2]);
  return [a,x];
 }));
 for(let d=1;d<=48;d++){
  const C=new Map();
  for(const a of A){
   const w=S.get(a)[d];C.set(w,(C.get(w)||0)+1);
   for(const b of A)if(b<a){
    checks++;if((w===S.get(b)[d])!==condition(a,b,q,d))throw Error(JSON.stringify({q,a,b,d}));
   }
  }
  const g=gcd(d,24);
  max[g]=Math.max(max[g]||0,...C.values());
 }
}
console.log({checks,max});

```
