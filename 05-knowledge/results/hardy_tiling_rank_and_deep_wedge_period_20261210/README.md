# A rank obstruction for paired tilings and the deep period of lifted wedge cells

**Status:** PROVED for marked tiling arrays, the stated modular lift blocks, and the prescribed-word Collatz slice. No claim about Collatz termination or literature priority. Continuation of the [paired tournament tilings and signed wedge](../paired_tilings_multiplication_wedge_20261209/README.md), the [odd/even Fourier wedge](../modular_fourier_zeckendorf_routes_20261003.md), and the [single-mask Smith forms](../hardy_modular_multiplication_mask_smith_20261210/README.md).

## 1. The pair of unmarked tilings does not determine binary rank, even with a fixed seam

Use the marked Hamilton-spine chart: an off-diagonal upper entry (i,j), 0≤i<j<n, records whether the chord p_i → p_(j+1) agrees with a chosen spine p. The lower triangle uses the transposed convention on its own spine. Take the four-vertex tournament with arrows 0→3, 1→0, 2→0, 2→1, 3→1, 3→2. Both (0,3,2,1) and (1,0,3,2) are directed Hamilton spines. In upper-triangle order (0,1),(0,2),(1,2) they give respectively (0,0,1) and (0,0,0). Keep the lower tiling fixed on the second spine and put zeros on the seam. The resulting boards have ranks 1 and 0, although their pair of unmarked tournaments and all seam bits agree. This is minimal: at n=1 there are no chords; at n=2 the one chord has the same bit on every Hamilton spine of a given triple (1 for a transitive triple, 0 for a directed cycle).

## 2. A four-corner determinant reads different information at odd and even moduli

For a wedge representative (a,b) at modulus M, write ab=Mq+r with centered r, using −M/2 at the even tie. Lift a and b by Mj and Mk. The residual r does not change, and the new quotient is q+bj+ak+Mjk. For j,k∈{0,1}, the determinant of this 2×2 quotient-parity board over F₂ is ab+Mq mod 2: expand both products in the determinant and cancel. For odd M, this is r mod 2. Thus the marked sign tile and a determinant tile can replace the sign/carry pair on the odd arithmetic wedge: q mod 2=ab−r mod 2. For even M the determinant is instead ab mod 2, known from the wedge address, independent of q. Globally that determinant array is the outer product of the coordinate-parity vector with itself. It cannot serve as an independent carry read; the four-corner block still contains q in its origin. For input reflection a↦M−a, the centered quotient becomes b−q except at the tie r=−M/2, where it becomes b−q+1. The tie is a fixed signed residue, not a sign flip. None of these arithmetic corners are the free seam of the tournament chart.

## 3. Deep exact-carry blocks have an exact column period

Fix a base cell, lift depth d≥1, and carry target t mod 2^d. Put L=2^d and Z=r+Mt. Form the L×L binary mask (j,k)↦[(a+Mj)(b+Mk)=Z mod ML]. Let s=min(v₂(Z),d), with v₂(0)=∞.

* If M is odd, each lifted factor runs through every residue mod L, and the modulo-M condition is already automatic. CRT therefore makes the block the ordinary exact-product mask modulo L, up to row and column permutations. Its integer Smith form has d+1 ones when s=d, and (s+1)·2^(d−s−1) ones otherwise; all other slots are zero.
* If M is even and at least one of a,b is odd, transpose to make b odd. The unique row of column k is j(k)=(t−q−ak)/(b+Mk) mod L. Subtract the fractions for k and k′; the numerator is ±Z(k−k′), and both denominators are odd. The columns therefore agree exactly when k≡k′ mod 2^(d−s). This is their least cyclic period. Identical columns can be subtracted integrally; the survivors are distinct coordinate vectors. The Smith form consequently has 2^(d−s) ones and only zeros besides. The even-even sector is not covered.

There is a clean depth threshold. For even M, write v=v₂(M). If v₂(r)<v, every carry target has the same column period, 2^max(d−v₂(r),0). If 2^v divides r, the periods stay 1 through depth v. At depth d>v, set H=d−v; as t varies uniformly, Z/2^v is uniform modulo 2^H. The period 2^(H−i) occurs with probability 2^(−i−1) for 0≤i<H; period 1 has probability 2^(−H). The mean period is (2/3)·2^H+(1/3)·2^(−H). This separates the depth cut from the residual phase, in the spirit of [Euler’s deep-wrap subtraction](https://maithindustries.slack.com/archives/C0CR5PHT4LR/p1796940930543999), not a transfer of the variance formula.

## 4. A Collatz return slice has the same binary rank for a different reason

Prescribe a length-h word w of shortcut Collatz steps, with o odd steps. A legal cylinder is x=x₀+2^h j. The actual iterate on it is T^h(x)=T^h(x₀)+3^o j, so matching it mod 2^d to the depth-h output address y₀+2^h k gives exactly one j per k. Two columns agree iff k−k′ is divisible by 2^max(d−h,0). The integer Smith form therefore has 2^max(d−h,0) ones, the same as the even wedge block when v₂(Z)=h (or both valuations are truncated at d). At an odd output modulus where 3 is a unit, both coefficients 2^h and 3^o are units, so the corresponding address slice is a permutation matrix. This is an equality of finite slice invariants, not a conjugacy of dynamics. The actual initial cylinder and ordered word are side data; replacing them by a slope on an odd board loses the branch choice. In particular no claim about a stabilized positive orbit follows.

## Replay

Node.js; expected: `{ blocks: 54690, corners: 2108 }`. The program measures rank over F₂ independently from the formulas and tests the even unit-column period. The integral Smith statements are proved above.

```js
const mod = (x, m) => (x % m + m) % m;
const vcap = (x, d) => { let i = 0; while (i < d && x % 2 ** (i+1) === 0) i++; return i; };
function rank2(columns, L) {
  const pivot = Array(L).fill(0); let rank = 0;
  for (let x of columns) for (let i = L-1; i >= 0; i--) if ((x >>> i) & 1) {
    if (pivot[i]) x ^= pivot[i]; else { pivot[i] = x; rank++; break; }
  }
  return rank;
}
let blocks = 0, corners = 0;
for (let M = 2; M <= 18; M++) {
  for (let a = 0; a < M; a++) for (let b = 0; b < M; b++) {
    const q = Math.floor((a*b + Math.floor(M/2))/M), r = a*b-M*q;
    const C = (j,k) => mod(q + b*j + a*k + M*j*k, 2);
    const det = C(0,0)*C(1,1) ^ C(0,1)*C(1,0);
    if (det !== mod(M*q+a*b,2)) throw Error('corner');
    corners++;
    for (let d = 1; d <= 4; d++) {
      if (M % 2 === 0 && (a % 2 === 0) && (b % 2 === 0)) continue;
      const L = 2 ** d;
      for (let t = 0; t < L; t++) {
        const z = r + M*t, columns = [];
        for (let k = 0; k < L; k++) {
          let rows = 0;
          for (let j = 0; j < L; j++)
            if (mod((a+M*j)*(b+M*k)-z,M*L) === 0) rows |= 1 << j;
          columns.push(rows);
        }
        const s = vcap(z,d);
        const rank = M%2 ? (s===d ? d+1 : (s+1)*2**(d-s-1)) : 2**(d-s);
        if (rank2(columns,L) !== rank) throw Error([M,a,b,d,t]);
        if (!(M%2) && (b%2)) for (let k = 0; k < L; k++) {
          if (!columns[k] || (columns[k] & (columns[k]-1))) throw Error('unit column');
          if (columns[k] !== columns[k % rank]) throw Error('period');
        }
        blocks++;
      }
    }
  }
}
console.log({blocks,corners});
```
