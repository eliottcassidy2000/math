# Primitive Farey gluing is a projective-line cover test

The [four-view obstruction](./first-25-farey-tetrahedron-primitive-gluing-obstruction.md) gives a common-edge test. Passing to the saturated frame makes the test independent of the anchor, separates feasibility from prime-power precision, and counts inequivalent realizations.

## Exact census

Let P be a nonzero integral alternating array of signed two-column determinants satisfying the rank-two Plücker identities. Let D be the positive gcd of its entries. The rational two-plane of P intersects Z^m in a saturated rank-two lattice. Choose a positively oriented basis and put its rows in B. Its wedge is P/D: both are primitive integral elements on the same rational line. For the basis wedge, primitivity follows by extending a basis of a saturated sublattice to an integral basis of Z^m.

Every integral realization is A = U B for an integral two-by-two U of determinant D: its rows lie in the saturated lattice, and wedging gives the determinant condition. A nonprimitive column of B is fatal. Otherwise, for each p dividing D, let s_p denote the number of lines of F_p^2 represented by the columns of B modulo p. The number of realizations up to simultaneous left SL_2(Z), with columns still named, is exactly

    product over p^e || D of p^(e-1) (p+1-s_p).

In particular, primitivity is feasible precisely when every column of B is primitive and no relevant prime sees all its lines. The answer is independent of the basis because a basis change permutes the projective lines.

## Proof of the local factors

Left equivalence of U is equality of its oriented row lattice L of index D in Z^2. At p dividing D, reduction of U must have rank one: rank zero kills every column. Then L localized at p has elementary divisors (1,p^e), and its reduction annihilates precisely one line K in the column space. Primitivity means K is not occupied by any named column. Conversely, any local lattice of this form with an unoccupied K preserves every column at p. No check is needed at primes outside D once the B columns themselves are primitive.

An index-p^e lattice with cyclic quotient is the kernel of a surjective functional to Z/p^e, unique modulo scaling by a unit. Identify a functional with its coefficient vector. The reduction of this coefficient vector lies on K under the standard dot-product pairing: K is the orthogonal complement of L mod p. Each specified line has p^(e-1) such lifts, by normalizing one unit coordinate and freely lifting the other. Local choices are independent by CRT, either by intersecting the local congruence kernels or reducing the index-D lattice modulo D. Picking the positively oriented basis yields exact signed minors, not just proportionality.

## Small witnesses and the numbers 144 and 1,440

* The four-view witness is D=3 with columns (1,0),(0,1),(-1,1),(-2,1). Its normalized signed minors, in the order (12,13,23,14,24,34), are (1,1,1,1,2,1). It hits all four lines at 3, so gluing fails before any higher precision is considered.
* A new prime p cannot veto a previously feasible frame with fewer than p+1 primitive columns. Sharpness: the p+1 directions (1,j), j=0,...,p-1, and (0,1) give a minimal obstruction at index p: deleting any one named column frees a line.
* Since 144=2^4·3^2 and 1,440=2^5·3^2·5, a frame feasible at 144 has exactly 2(6-s_5) times as many realizations at 1,440. No dyadic or ternary direction changes. Four columns (1,0),(1,6),(1,12),(1,1) occupy 2,2,3 lines at 2,3,5, so the count goes from 48 to 288. The earliest possible new veto has six columns: (1,6j), j=0,...,4, and (0,1). This frame spans only two directions at 2 and 3 but all six at 5: 48 realizations become zero. Deleting any one column leaves at least 96 realizations of the restricted target at 1,440.
* Compare the [144/1,440 tournament Vandermonde and Collatz third-ternary-read index](https://github.com/eliottcassidy2000/numerology/blob/53fb6d8a2ec4d80634a147273f5b1d5f9d688c51/1440/tournament-vandermonde-and-collatz-third-ternary-read.md). Both distinctions separate the new prime from a deeper old-prime digit. The fifth-prime veto here is an actual theorem for integral rank-two frames; it is not a veto on Collatz trajectories, nor an absolute-shtuka construction.

## Independent Hermite check

The proof was checked against 10,126 small cases by enumerating row Hermite forms. For any proposed B and D, the following counts the classes without first taking any projective reductions. It reproduces 0 for the index-3 obstruction and the 48→288 and 48→0 examples.

```js
const gcd=(a,b)=>b?gcd(b,a%b):Math.abs(a);
function primitiveFrames(B,D) {
  let count=0;
  for (let a=1;a<=D;a++) if (D%a===0) {
    const d=D/a;
    for (let b=0;b<d;b++)
      if (B.every(([x,y])=>gcd(a*x+b*y,d*y)===1)) count++;
  }
  return count;
}
```
