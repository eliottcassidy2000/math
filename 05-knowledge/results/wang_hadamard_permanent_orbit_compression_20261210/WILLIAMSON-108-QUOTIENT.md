# An index-nine certificate at order 108, and its four blind cases

The [six length-27 Williamson representatives in MathCheck](https://cs.uwaterloo.ca/~cbright/willsat/williamson-27.txt) have ambient order-108 permanent residues

    0, 0, 18, 0, 0, 9 (mod 27).

The third and sixth representatives are therefore certified by the 3-adic quotient method; the other four are **blind at this modulus, not zero-permanent claims**. This is an independent local test, not a claim to extend the smallest known nonvanishing order: [Lavi's problem page](https://yair-lavi.com/mincs-list/problem-5/index.html) reports a broader 2-adic result for orders below 512, but does not supply its proof there. That result was not used in this calculation.

## From 108 to 36 rows

Sum the entries on each residue class mod 9 of each of the four length-27 rows, giving four symmetric length-nine rows with entries in {−3,−1,1,3}. The corresponding 36-row Williamson array Q is the orbit quotient for translation by nine, whose cyclic subgroup has order three. Translation by one generates C₂₇. By the [cyclic lifting lemma](CYCLIC-LIFT.md), the exact mod-27 permanent of the original array is per(Q) mod 27. The odd orbit size means there is no change of sign powers in the quotient.

The source rows were checked directly against symmetry and every periodic autocorrelation equation. The quotient rows were checked against QᵀQ=108I, also a consequence of restricting the ambient Gram operator to vectors constant on the orbits. Thus y=Qx over F₃ has norm zero, and, since its dimension is 36, its number of zero coordinates is divisible by three when x is a sign vector. Terms with such a zero vanish mod 27, so the [ternary fiber evaluator](WILLIAMSON-36-TERNARY-FIBERS.md) applies unchanged. An independent dihedral prefix-orbit sum using the same actual integer Q checks all six residues.

| MathCheck row (1-based) | Circulant sums in input order | Ternary rank | Half full-support outputs | Half contributing signs | per(H) mod 27 |
|---|---|---:|---:|---:|---:|
| 1 | 1,1,5,9 | 18 | 324 | 58,932 | 0 |
| 2 | 1,1,5,9 | 18 | 324 | 60,732 | 0 |
| 3 | 1,−3,−7,−7 | 18 | 444 | 81,096 | 18 |
| 4 | 1,−3,−7,−7 | 18 | 336 | 62,844 | 0 |
| 5 | 1,−3,−7,−7 | 18 | 324 | 62,424 | 0 |
| 6 | −3,5,5,−7 | 18 | 228 | 41,292 | 9 |

Rows 3–5 have *exactly the same signed augmentation vector* and the same two truncated cyclic Smith exponents (0,9), yet row 3 certifies and the other two do not. This rules out determining this certificate from those invariants alone. The Williamson equivalence operations of simultaneous cyclic relabeling, coefficient signs and coefficient permutations induce signed row/column equivalence, or transposition on the array. For the coefficient operations, use right multiplication by a quaternion: multiplying by a basis unit permutes the four coefficient positions up to signs, giving transitivity on the real position, while automorphisms of the imaginary axes implement all permutations of the other three up to signs. Axis half-turns together with quaternion conjugation give individual imaginary sign flips, and global negation gives the remaining real sign flip. The permanent can change only by an overall sign under those operations, so vanishing of the residue and the certification scope do not depend on the chosen representative.

## Small replay input

These are the independent entries at distances 0,1,2,3,4 in the six compressed rows. The other four entries are reversed from distances 1 through 4. Paste this after the `solve` definition in the [ternary fiber replay](WILLIAMSON-36-TERNARY-FIBERS.md), in place of its fixed test cases.

```js
const compressed = [
  [[-3,1,1,1,-1],[-3,3,-1,-1,1],[-3,-1,1,3,1],[1,-1,1,3,1]],
  [[-3,1,1,-1,1],[-3,3,1,1,-3],[1,1,-1,1,1],[-3,1,1,1,3]],
  [[-3,-1,3,-1,1],[-3,1,1,-1,-1],[1,1,-1,-1,-3],[-3,1,-1,1,-3]],
  [[1,3,-1,-1,-1],[1,-1,1,-3,1],[-3,-3,1,1,-1],[1,-1,-3,1,-1]],
  [[-3,3,1,-1,-1],[1,-3,-1,1,1],[1,1,-3,-1,-1],[1,1,-3,-1,-1]],
  [[1,-1,-3,1,1],[1,1,1,1,-1],[1,-3,1,3,1],[-3,1,-1,1,-3]]
];
for (const blocks of compressed) {
 const q = Array.from({length:36}, (_,i) => Array.from({length:36}, (_,j) => {
   const s=W[i/9|0][j/9|0], d=mod(j%9-i%9,9);
   return Math.sign(s)*blocks[Math.abs(s)-1][Math.min(d,9-d)];
 }));
 for(let i=0;i<36;i++)for(let j=0;j<36;j++)
   if(q.reduce((z,r)=>z+r[i]*r[j],0)!==(i===j?108:0))throw Error("Gram");
 console.log(solve(q,27));
}
```

A higher-power residue of this *same* 36-row Q is not a certificate for its ambient H. At the next lift the subgroup is trivial and the ambient array has 108 rows again. Any claim to certify the four blind cases by raising the modulus must account separately for the omitted full C₂₇ orbits.
