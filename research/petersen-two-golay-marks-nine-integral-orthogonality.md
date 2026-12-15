# Two Petersen marks give ternary Golay; nine are needed for integral orthogonality

Keep the ten hemi-icosahedral face reports and the saturated ternary frame of the [Petersen erasure calculation](https://github.com/eliottcassidy2000/math/blob/1e27e81d21b2f655d99ae5340c82456744294faa/research/gauss-petersen-hemi-icosahedral-erasure-arithmetic.md). Write the six latent coordinates as (x1−x6,…,x5−x6,3x6). Then the face matrix L has the first five original incidence columns and a sixth constant column. Two additional marked reports, namely the sixth latent coordinate and the sum of all six latent coordinates, give the **extended ternary Golay [12,6,6] code** over F3. Either one by itself gives [11,6,5]. They retain the lifted common offset, improve the ten-report distance from four to six, and work as distance-six probes at every ternary precision where the saturated coordinate is allowed.

But if the same ten integer face rows are held fixed and one asks for standard-dot-product self-orthogonality at the next precision, the exact cost is **nine** additional rows, already modulo 9. Nine also suffice over Z_3. This is a different requirement from distance six. The two Golay marks cannot be lifted to satisfy it.

## Golay marks

Every vertex is in five faces and every pair is in two. Let u be the six-coordinate all-ones vector and e the final standard basis vector. Use the literal integral Gram matrix (its reduction is 2 u u^T − e e^T):
```
L^T L = [[3I_5+2J_5, 5*1_5], [5*1_5^T, 10]].
```
Appending u^T,e^T kills the Gram matrix over F3. The expanded code has dimension six and is self-dual. Every nonzero word has weight divisible by three, and its first ten positions have weight at least four by the source census. Thus its minimum distance is at least six; a minimum weight-four word of the old code necessarily gains exactly two positions, making the distance six. Puncturing either appended position gives distance five. The weight enumerator is 1+264 z^6+440 z^9+24 z^12, by the short replay below. This identifies the code without needing uniqueness; for the classical characterization by parameters see [Pless, More on the uniqueness of the Golay codes](https://www.sciencedirect.com/science/article/pii/0012365X92905692). Self-duality and the size of the error spheres also make either puncture a perfect two-error code (1+11·2+binom(11,2)·4=3^5).

In fact these are the only single projective marks that raise distance to five, as the replay checks by evaluating all 364 projective linear forms on the 30 minimum support directions. For both marks together the same distance six holds modulo 3^k: divide any nonzero input by its smallest valuation and reduce, then realize a weight-six word at the top digit. For the actual face frame the sixth latent coordinate must be a multiple of 3, so the latter realization applies when k≥2. The two marks in original inputs are 3x6 and ∑x_i−3x6. They vanish on precisely the necessary ternary kernel as part of the full augmented report.

## Integral obstruction and optimal repair

Write S=−L^TL. We seek t rows, collected in B, satisfying B^TB=S modulo 9. Reduction of S modulo 3 has rank two, with nonsingular quotient of square determinant (it is the sum of the two squares u,e). Its radical is
```
U = { x6=0, x1+…+x5=0 }.
```
On U the divided form S/3 is minus the ordinary dot product on the first five coordinates; to compute it, lift vectors with x6=0 and with the sum exactly zero. Changing those lifts by multiples of three leaves the divided form unchanged because U is the radical modulo three. The determinant in the basis e_i−e5, 1≤i≤4, is 5≡2 modulo 3. The four-dimensional form is nonsplit, and its largest totally isotropic subspace has dimension one. Indeed a split 4-space has determinant square, as two hyperbolic planes have determinant (−1)^2. There is an isotropic line, for example (1,1,1,0,0,0) modulo three.

Let r be the rank of B modulo three. Its kernel lies in U; it is totally isotropic for that divided form, since pairing two outputs divisible by 3 contributes zero mod 9. Thus r≥5. In the standard nondegenerate ambient dimension t, the image V has dimension r and radical r−2, so t≥2r−2≥8. At t=8 equality forces r=5 and a three-dimensional radical. Removing three hyperbolic planes through it leaves a plane of nonsquare determinant, because the original determinant is one. But that remaining plane would have to be V/rad(V), whose determinant is square. Contradiction. So t≥9.

Over Z_3, split off the unimodular binary block of S, isometric to <1,1>, and write the rest as three times a unimodular rank-four form T. Its reduction is the same nonsplit divided form just computed. A nonzero isotropic residue lifts by Hensel to a primitive isotropic vector, and splits off a hyperbolic plane over Z_3. Diagonalize the remaining unimodular binary part of T as <a,b>. Thus S is isometric to
```
<1,1> ⊕ 3 H ⊕ <3a,3b>,
H = [[0,1],[1,0]].
```
In three separate hyperbolic planes with basis (v,w) and v·w=1, realize these last four coordinates by (v,3w) in the first plane, and v+(3a/2)w, v+(3b/2)w in the other two. The requisite ambient form <1,1>⊕ H^3 has rank eight and determinant −1. Append <2>; the resulting rank-nine ambient form has square determinant modulo 3, so is isometric to the ordinary nine-coordinate form over Z_3. Here the standard classification of nondegenerate forms over F3 lifts by successive corrections: after lifting a basis modulo 3, adjust it at each digit by I+3^j X; the linear correction X^T G+G X surjects onto symmetric matrices because 2 and G are invertible. This gives the nine-row repair over Z_3 and all finite powers. It claims neither an integral real positive-dot orthogonal repair nor an absolute shtuka.

## Replay of the finite mark census
```js
const rows=[52,26,35,13,41,14,19,21,38,56]
 .map(n=>[0,1,2,3,4].map(i=>(n>>i)&1).concat(1));
const all=Array.from({length:729},(_,k)=>Array.from({length:6},()=>{
  const x=k%3; k=(k-x)/3; return x;
}));
const projective=all.filter(x=>x.find(Boolean)===1);
const d=(x,y)=>x.reduce((a,b,i)=>a+b*y[i],0)%3;
const wt=(r,x)=>r.filter(y=>d(x,y)!==0).length;
const min=projective.filter(x=>wt(rows,x)===4);
const marks=projective.filter(y=>min.every(x=>d(x,y)));
const enumerator={};
for(const x of all) {
 const k=wt(rows.concat(marks),x); enumerator[k]=(enumerator[k]||0)+1;
}
console.log(min.length,marks,enumerator); // 30; e6 and u; {0:1,6:264,9:440,12:24}
```

Older transfer points: [tetrahedral face XOR and dodecahedral books](https://github.com/eliottcassidy2000/math/commit/4a315e59a75e56d3db8baedca25d8a3ee83b5d57); [ramified Witt projective determinant precision](https://github.com/eliottcassidy2000/math/commit/48032685325f0119812e67ac712f9f31404d3c3f); [Berggren four-port Platonic curvature](https://github.com/eliottcassidy2000/math/commit/e0236d32d9b4a9067b0e0355857d8ee9ed4731b2). The bridge is an exact finite test: a low-digit witness that closes a form need not be a cheap extension of the same marked comparison across all digits.
