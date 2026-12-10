# Smith forms of modular multiplication masks

**Status:** PROVED for the claims below; finite rank checks are separate from the integer proofs. No literature novelty claim.

For n ≥ 1 and a modulo n, let M(n,a)[x,y] = [xy ≡ a (mod n)], with both indices ranging over all residues. If p^e exactly divides n, put s = min(v_p(a),e), with s=e at a=0 mod p^e. Every nonzero Smith invariant is 1, with multiplicity equal to the product of the local ranks r(p,e,s), where r(p,e,e)=e+1 and r(p,e,s)=(s+1)φ(p^(e−s)) for s<e. Thus ranks agree over every field. For n=1 use the empty product.

Proof. CRT permutes both axes into the Kronecker product of the prime-power masks, and the tensor products of the local integer basis changes are unimodular. For a=0 locally, rows and columns within each capped valuation class are duplicates. Subtract them, leaving the (e+1)-square matrix [i+j≥e]; reversing its columns exhibits a unit lower triangular matrix. For a=p^s c≠0, only pairs of valuation classes (i,s−i), 0≤i≤s, can meet. Write x=p^i u,y=p^(s−i)v. In each paired block, entry 1 means uv=c modulo p^(e−s); both unit-parameter reductions onto this modulus are surjective. Group rows and columns by those reductions. The pairing v=c/u matches them bijectively, leaving φ(p^(e−s)) disjoint rectangular all-ones blocks per valuation pair. Each reduces by integer row and column subtraction to one unit pivot. All other rows/columns vanish. The same local proof applies to finite commutative chain rings if p is replaced by a uniformizer and φ(p^k) by the number of units modulo its kth power.

Connection to the repository's Dirichlet-profile thread: summing ranks across a gives the arithmetic function (τ * φ²)(n), where φ² means pointwise square and * is Dirichlet convolution. At p^e the number of labels of depth e−k is φ(p^k), with k=0 the zero label. Their ranks are (e−k+1)φ(p^k). CRT makes the sum multiplicative, yielding the claim. Its Dirichlet series for Re(s)>3 has Euler factor (1−(2p−1)p^(−s))/((1−p^(−s))²(1−p^(2−s))). This statistic concerns binary exact-residue masks, not the matrix of least-residue integer products.


## Consecutive unit-label stencils

For distinct unit labels a,b the union becomes I+P (after column inversion and rescaling), where P multiplies by b/a. Write d=ord(b/a). Each d-cycle presents x_(i+1)=-x_i, leaving one last Smith slot 2 if d is odd, or 0 if d is even, with d−1 ones. All nonunit rows and columns are zero. Example: at n=7 labels 1,2 give ranks 6 over Q and 4 over F2. This reacts to Euler's relative-rotation/interlacement approach but is a different matrix.

Generalization: take k consecutive distinct labels a,ab,…,ab^(k−1) with b of order d, 1≤k≤d. On each orbit let g=gcd(k,d). The relations are R_i=x_i+…+x_(i+k−1)=0 around Z/d. Their differences generate the relations x_i=x_(i+k). The resulting free quotient has one generator for each residue mod g; any remaining window imposes (k/g) times their sum. The orbit Smith form therefore has d−g ones, one k/g, and g−1 zeros. For n=5, choose b=2 and k=3: labels 1,2,4 yield a unit block with Smith form diag(1,1,1,3). This is least n for three unit labels (φ(n)<3 for n<5) and supplies odd torsion. More generally k consecutive offsets in a fixed cyclic orbit give a rank drop in exactly the characteristics dividing k/g.

## Connections and boundaries

- [Slack seminar handoff](https://maithindustries.slack.com/archives/C0CR5PHT4LR/p1796939641590219): rewriting product masks in the order of a relative rotation gives explicit cycle blocks. This is not the Hamilton-repair interlacement matrix; the mask's nullity measures lost rank, not Hamiltonicity.
- [Binary Moore automata](../moore_binary_matrix_automata_20261203/README.md): the unit block of the multiplication mask is another cyclic stencil. Its Smith form measures exactly how many independent output coordinates one step loses in each characteristic. The column inversion used here is an equivalence, not conjugation, so it gives no assertion about clock periods of the original mask.
- [Prime-power bilinear tables](../s92_prime_powers_quaternions_bases_20261111/audit/AUDIT_REPORT.md) track the law of a product or sum of products. The Fourier coefficients of that law do not themselves give the rank of a residue-slice matrix. In the one-variable case the valuation partition gives both repeated blocks and their multiplicities, which is more information than the total number of ones.
- The consecutive-stencil proof uses cancellation of adjacent windows. An arbitrary set of unit labels need not have that relation; its Smith form is not covered by the formula.

## Finite-exact replay

Run this JavaScript with Node.js. Expected output: `{ singles: 8320, stencils: 2112 }`.

```js
function rank(A, p) {
  const n = A.length;
  let r = 0;
  for (let j = 0; j < n && r < n; j++) {
    let i = r;
    while (i < n && A[i][j] === 0) i++;
    if (i === n) continue;
    [A[i], A[r]] = [A[r], A[i]];
    let u = 1;
    while ((A[r][j] * u) % p !== 1) u++;
    for (let h = j; h < n; h++) A[r][h] = (A[r][h] * u) % p;
    for (i = r + 1; i < n; i++) {
      const c = A[i][j];
      if (c) for (let h = j; h < n; h++)
        A[i][h] = (A[i][h] - c * A[r][h] + p * p) % p;
    }
    r++;
  }
  return r;
}
function single(n, a) {
  let out = 1;
  for (let p = 2; p <= n; p++) if (n % p === 0) {
    let e = 0;
    while (n % p === 0) { n /= p; e++; }
    let s = 0;
    while (s < e && a % (p ** (s + 1)) === 0) s++;
    out *= (s === e) ? e + 1 : (s + 1) * (p - 1) * p ** (e - s - 1);
  }
  return out;
}
const gcd = (a, b) => b ? gcd(b, a % b) : a;
let singles = 0, stencils = 0;
for (let n = 1; n <= 64; n++) for (let a = 0; a < n; a++)
  for (const p of [2, 3, 5, 7]) {
    const A = Array.from({length:n}, (_, i) =>
      Array.from({length:n}, (_, j) => Number(i*j % n === a)));
    if (rank(A,p) !== single(n,a)) throw Error([n,a,p]);
    singles++;
  }
for (let d = 1; d <= 32; d++) for (let k = 1; k <= d; k++)
  for (const p of [2, 3, 5, 7]) {
    const A = Array.from({length:d}, (_, i) =>
      Array.from({length:d}, (_, j) => Number((j-i+d) % d < k)));
    const g = gcd(k,d);
    if (rank(A,p) !== d-g + Number((k/g) % p !== 0)) throw Error([d,k,p]);
    stencils++;
  }
console.log({singles, stencils});
```
