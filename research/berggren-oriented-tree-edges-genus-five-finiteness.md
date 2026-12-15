# Rational Berggren orientations have only finitely many inherited edges

A fixed orientation twist can have infinitely many rational parent parameters without preserving infinitely many edges in the primitive Pythagorean tree. In fact, even allowing the twist to vary, only finitely many **same-twist** rational parent–child edges exist. At least one exists: on twist −3, the middle edge (2,1) → (5,2) lifts.

Use the [shared-edge resultants](https://github.com/eliottcassidy2000/math/blob/6d1dc270de41e46a8d4f2a75f0dd61491f332ab8/research/weil-berggren-shared-twist-edge-and-periodic-gilbreath-discriminants.md). In the binary quartic coordinate put

    Q(X,Y) = 3X^4 − 16X^3Y + 30X²Y² − 32XY³ + 27Y^4,
    G±(X,Y) = 3(X²+Y²)² ± 8XY(X²−Y²).

The parent sees Q, the two outside children see exactly G+, the middle child sees G−. A common rational twist is locally soluble on a single parent chart and hence must be −3 by the resultants and the single-parent twist law in that proof. A simultaneous rational lift then asks that 3Q(t,1) and one of 3G±(t,1) be rational squares.

## Why the edge curves have genus five

Each of the three quartics is squarefree. For Q, Euclidean remainders of Q and its derivative mod 7 in ascending coefficient convention are (0,3,6), (3,3), (3), then zero. The G forms are unimodular substitutions of Q. Their three pairwise resultants are nonzero, so over the algebraic closure each quartic has four distinct branch points disjoint from the other two sets; the quartic leading coefficients are nonzero and infinity is unramified.

For the pair Q,G+ or Q,G−, adjoining both square roots gives a connected geometric degree-four cover of the parameter line: the square classes are independent since they have disjoint simple zeros. At each of its eight branch points, inertia has order two. Riemann–Hurwitz gives 2g−2=−8+8·2=8, hence genus five. By [Faltings’s theorem](https://doi.org/10.1007/BF01388572), each smooth projective edge curve has finitely many rational points, and hence finitely many primitive Berggren edges arise. This does not compute the rational points or give an effective largest height. The same method with all three distinct square roots gives a geometrically connected degree-eight cover with twelve branch points, all inertia two; 2g−2=−16+12·4=32, giving genus seventeen for simultaneously lifting parent and all three children. The two identical outside reads do not create a fourth independent square root.

## A lift that survives and a finite replay

At (2,1), Q=3, G+=123, G−=27. The parent and middle child therefore give the squares 9 and 81 after multiplying by 3; the outside children do not. Both vertices are in the primitive positive tree. In the exact finite census over coprime opposite-parity pairs with 1≤n<m≤1024, the five individual split parents are (2,1),(5,2),(11,2),(12,7),(146,55). Only the middle edge out of (2,1) is inherited in that range. This does not exclude further edges at larger height.

```js
const gcd=(a,b)=>b?gcd(b,a%b):a;
const square=x=>{if(x<0n)return false;let r=BigInt(Math.floor(Math.sqrt(Number(x))));while(r*r<x)r++;while(r*r>x)r--;return r*r===x;};
const q=(x,y)=>3n*x**4n-16n*x**3n*y+30n*x*x*y*y-32n*x*y**3n+27n*y**4n;
const hits=[], edges=[];
for(let x=2n;x<=1024n;x++)for(let y=1n;y<x;y++){
 if((x-y)%2n===0n||gcd(x,y)!==1n||!square(3n*q(x,y)))continue;
 const h=[square(3n*q(x+2n*y,y)),square(3n*q(2n*x+y,x)),square(3n*q(2n*x-y,x))];
 hits.push([String(x),String(y)]);if(h.includes(true))edges.push([String(x),String(y),h]);
}
console.log(JSON.stringify({hits,edges}));
```

**Subsequent stronger result for full stars.** The [rank-zero child-product quotient](https://github.com/eliottcassidy2000/math/blob/59690ce56f19e385742c818260867ca9f3777027/research/berggren-no-simultaneous-middle-and-outside-rational-orientation.md) obstructs simultaneous rational middle and outside lifts on every primitive positive parent. Thus the full genus-seventeen star has no rational point in the primitive positive region. The genus-five argument still applies to individual inherited edges and does not enumerate them.
