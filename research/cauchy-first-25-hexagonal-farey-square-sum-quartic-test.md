# When a hexagonal Farey edge is also a square-sum edge

On the rational circle, keep the squared hexagonal norm Q(u,v)=u²+uv+v² as a label, separate from the printed badges and from Farey denominators. Two primitive rays are adjacent if their determinant is ±1. The [first-25 dual atlas](https://github.com/eliottcassidy2000/math/blob/d6c1bdcba1bf2716108e4cda3eb0f6a0de80144f/research/fermat-first-25-farey-gauss-eisenstein-norm-divisor-ghost-triangles.md) found the single edge {1,3} with square-sum norm labels through norm 25. There is a complete arithmetic test at all sizes.

For a given square total k² there are no such edges if k is odd. For even k≥2, their number as **unordered norm-label pairs** is exactly

    r₂(k⁴−3)/8 = (1/2) Σ_(d|k⁴−3) χ₄(d),

where r₂ counts ordered, signed representations as two squares and χ₄ is the real character modulo 4 (zero on even inputs). This counts norm pairs, not the number of boundary edges with those labels. The first new edge by norm cutoff is **{43,57} at norm 57**, from rays (1,6) and (1,7). If instead ordered by square root of the sum, the first new edge is **{3,61} at k=8**, from rays (1,1) and (4,5). The two thresholds answer different questions.

## Why the test is sufficient over the integers

For a Farey basis with norms A,B, its doubled Gram matrix has diagonal 2A,2B and integral cross entry S, with determinant 3. Thus 4AB−S²=3. If A+B=k² this becomes

    (A−B)²+S²=k⁴−3.

For odd k the right side is 6 mod 8, impossible. For even k any representation has one even entry E and one odd entry S. Set A=(k²−|E|)/2 and B=(k²+|E|)/2; these are positive and yield a positive even integral Gram matrix of determinant 3. That lattice is the hexagonal lattice: choose a shortest nonzero vector (necessarily primitive), complete it to a basis, and translate the second basis vector by integer multiples of the first so that the absolute cross term is at most half the first squared length. With doubled squared length 2a, the determinant is at least 3a²; hence a=1. The determinant then forces the second doubled length 2 and cross term ±1. Reversing the basis operations realizes the desired rays. The even component cannot be zero, since k⁴−3 square would force (k²−S)(k²+S)=3 and k²=2. Both components are thus nonzero and have different parity, giving eight signed ordered representatives per pair. The ordinary Gaussian divisor formula gives the second count.

The test is a literal bridge between the triangular lattice and the square lattice: one asks for determinant 3 in the Gram matrix, then reads r₂ of the quartic residual. It is stricter than checking A and B as separate primitive norms.

## Square totals with root in the first 25

All unlisted k in 1…25 have no edge. By contrast, in a *norm* cutoff at 25 only the first pair fits.

| k | unordered norm-label pairs |
|---:|---|
| 2 | (1,3) |
| 8 | (3,61) |
| 10 | (7,93), (43,57) |
| 16 | (57,199) |
| 20 | (3,397), (73,327) |
| 22 | (31,453), (201,283) |

Any candidate with both labels ≤57 has sum ≤114 and hence k≤10. The listed rows show that {43,57} really is the first new edge by norm cap. For k multiple of 3 the quartic residual has v₃=1, so it cannot be a sum of two squares; this is an additional global obstruction.

## The old label 3 generates infinitely many overlaps

Keep the ray (1,1) of norm 3. Its determinant-one neighbors, up to signs, are (t,t+1). Their norms are 3t²+3t+1. The square total condition is exactly

    (2k)²−3(2t+1)²=13.

The norm-one unit 7+4√3 preserves “first coordinate even, second odd.” The two positive reduced seeds are 4+√3 and 16+9√3. Indeed reduce a positive norm-13 element to [√13,(7+4√3)√13); its second coordinate is then a nonnegative odd integer less than 4√13, so the seven values 1,3,…,13 suffice. Only 1 and 9 give a square first coordinate. The seeds give {1,3}, {3,61} and then infinitely many further edges. This is an exact infinite extension of the first-25 fixture, not a claim that every quartic survivor lies on the 3-ray.

## Archive moves

- [The marked Farey half-turn table](https://github.com/eliottcassidy2000/numerology/blob/0dce18834f6878a01229c87b4f866c0fcb718733/atlases/first-25-farey-half-turn-repair-index.md) preserves the coordinates behind a printed label. Here it motivates verifying a primitive basis after finding candidate scalar labels.
- [The primitive Gaussian triangle area test](https://github.com/eliottcassidy2000/abstract-structures/blob/078b33e1862c40fccaf4f055cb854fefd151a270/abstract-concepts/hardy-farey-gaussian-length-triangle-gluing.md) turns a real geometry test into an integral one by lattice reduction. The analogous determinant here is 3 rather than 4 in the doubled Gram matrix.
- [The square-sum Euler clock at 25](https://github.com/eliottcassidy2000/math/blob/7370058893142cccffa3561bfa6fc720e2986ce0/research/fermat-square-sum-odd-shell-primes-degree-25-euler-clock.md) treats a marked square edge such as 9–16 as an integer statement. It prompted separating a norm cap from a root-of-sum cap before extrapolating the first 25.

```js
const rows=[];
for(let k=1;k<=25;k++){
 const N=k*k, row=[];
 for(let A=1;2*A<=N;A++){
  const B=N-A, x=4*A*B-3,s=Math.floor(Math.sqrt(x));
  if(s*s===x)row.push([A,B]);
 }
 if(row.length)rows.push([k,row]);
}
if(JSON.stringify(rows)!=="[[2,[[1,3]]],[8,[[3,61]]],[10,[[7,93],[43,57]]],[16,[[57,199]]],[20,[[3,397],[73,327]]],[22,[[31,453],[201,283]]]]")
 throw Error("table");
```
