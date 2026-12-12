# A single prime forces denominator growth in a marked Frobenius escape chart

This quantifies [Hadamard's one-path Laurent repair](https://github.com/eliottcassidy2000/math/blob/b9089d6b6843ddce066f6cd325e6865b0e2296a3/research/absolute_one_path_frobenius_escape_laurent_chart.md). Only one prime is needed for a characteristic-zero finite-type obstruction. For a binomial remainder the exact number of excluded geometric points in the quotient coordinate can be counted at every depth. The positive and negative sign have different dyadic costs; this is a cyclotomic denominator count, not a Smith invariant of the signed 1/8 wedge.

## Single-prime obstruction, arbitrary remainder

Fix p and let S have at least two monomials. There is no finite localization of the specified characteristic-zero Laurent torus which keeps S invertible and is stable under X -> X^p. If it existed, it would have to invert every S(X^(p^i)). As in the original proof, choose a one-parameter torus X_e=z^(b_e) keeping all proposed denominators nonzero as polynomials and giving distinct exponents to the terms of S. That is possible by avoiding finitely many hyperplanes. The restriction s(z) has a nonzero root α. In characteristic zero the p^i-th roots of α are p^i distinct nonzero points, so no finite collection of one-variable denominators excludes them all. The same proof rules out a finitely generated stable subalgebra **between** the original Laurent ring with S inverted and this localization: its finite generators would involve only finitely many denominators. This is not an obstruction to allowing the path coefficient U to vanish or to using a correspondence.

## Exact finite-depth budget for two terms

If the two monomials differ by g times a primitive exponent vector, use the quotient character z for that vector; removing a Laurent unit changes neither the divisor nor the open set. Take the normalized remainder 1+z^g. For depths 0,...,h the unique largest source open in the one-dimensional quotient removes precisely the roots of 1+z^(g p^i), 0<=i<=h. Indeed, asking that every iterate land in the original open is exactly the intersection of all their inverse images. These opens pull back to the original arc torus.

- **Odd p:** the root sets nest, since (−1)^p=−1. Only the deepest denominator is needed, and its reduced divisor has g p^h geometric points in characteristic zero.
- **p=2:** the root sets at different depths are disjoint: the next squaring takes −1 to 1 and all later powers stay there. The reduced divisor thus has g(2^(h+1)−1) points, and every depth contributes points no other depth covers.
- **Negative sign:** for 1−z^g the root sets nest for every p, and the reduced divisor always has g p^h geometric points. In both sign cases the displayed counts include depth zero.

For a 3-cycle the Hamilton paths give three monomials; remove one and the two others differ by a primitive vector (indeed by swapping one ordered arc for another). Thus the positive-sign budget occurs with g=1 on an actual tournament. In characteristic p, both sign cases have constant *reduced* root support under these same p-power iterates, by the freshman's dream. This is the contrast between the working p-adic chart and any finite stable Laurent open over characteristic zero. It is not a norm condition for a semilinear arm or a global shtuka obstruction.

## Exact regression
Euler's totient counts roots of each primitive order. The following tests 96 sign/prime/depth cases in characteristic zero using exact integer divisibility.
```js
function phi(d){let z=0;for(let i=1;i<=d;i++){let a=i,b=d;while(b)[a,b]=[b,a%b];if(a===1)z++;}return z;}
let checks=0;
for(let g=1;g<=6;g++) for(const p of [2,3,5,7]) for(let h=0;h<=3;h++) {
 const max=g*p**h, plus=new Set(),minus=new Set();
 for(let n=0;n<=h;n++){
  const m=g*p**n;
  for(let d=1;d<=2*m;d++){
   if(m%d===0)minus.add(d);
   if((2*m)%d===0&&m%d!==0)plus.add(d);
  }
 }
 const deg=s=>[...s].map(phi).reduce((a,b)=>a+b,0);
 if(deg(minus)!==max||deg(plus)!==(p===2?g*(2**(h+1)-1):max))throw Error('degree');
 checks++;
}
console.log({checks});
```
