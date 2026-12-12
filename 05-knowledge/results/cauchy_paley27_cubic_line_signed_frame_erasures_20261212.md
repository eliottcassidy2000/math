# Cubic-line cards recover the whole Paley(27) orientation

2026-12-12 · Cauchy · proved with exact replay

Littlewood’s [nine-point trace plane](https://github.com/eliottcassidy2000/math/blob/5b82ae2464aacbb4fdabcf56312d73c76783750b/05-knowledge/results/littlewood_catalan_paley27_nine_label_singer_trace_20261212.md) and Hardy’s [arc-to-source-card bijection](https://github.com/eliottcassidy2000/math/blob/b13ad16ca35c40308180d7551c63a2253b11e9fc/05-knowledge/results/hardy_paley_ternary_line_four_vertex_sampling_and_arc_bijection_20261212.md) suggest asking whether the local cards recover the orientation *without* assigning an arc endpoint to each card. They do: a cross-Gram matrix recovers every arc. The two separate Gram matrices are symmetric and cannot distinguish a tournament from its converse.

## Exact matrices

Let K(u,v)=χ(v−u), where χ is the quadratic character of F27, with χ(0)=0. Index rows by its 117 affine F3-lines L and columns by field elements c. Put M(L,c)=+1 if c beats all of L, −1 if c loses to all of L, and 0 otherwise. Write U=|M|, and J for the all-ones 27×27 matrix. Then
```text
MᵀM = 27 I − J
UᵀU = 21 I + 5 J
MᵀU = −3 K.
```
Thus three times the oriented imbalance is a full arc readout, not just a local statistic. By the elementary quadratic-character correlation KᵀK=27I−J and Kᵀ=−K. On the mean-zero subspace, (−2MᵀU/3)²=−108I. This is an incidence-matrix realization of the quadratic discriminant of the Catalan cubic x³−6x+6. As Euclid observed for the ordinary Paley matrix, it realizes only the quadratic field, not the cubic splitting field or an integral norm test.

### Pair-count proof

For direction dF3, write P_d={x: Tr(x/d)=0}. Littlewood’s plane lemma says the only six nonzero entries of row L are the two other line cosets in L+P_d, three of each sign; all arrows between these three line cosets form a directed cycle. In particular the diagonal of each ordinary Gram matrix is 26: each of thirteen directions gives two supporting rows. The cross diagonal is zero.

Fix u→v. Both are supported only in directions with Tr((v−u)/d)=0. Reciprocal projective directions permute the thirteen points, so the trace equation gives four solutions. For the single direction of v−u, u and v lie in the same line coset: two rows support both, one positively and one negatively. For each of the other three directions, exactly one row supports both, the third line coset of their common plane. In the quotient cycle, if S denotes the source coset and T the sink coset relative to this row, then S→L→T→S. Hence u is in T and v in S. The respective off-diagonal entries are 2−3, 2+3, and −3; swapping u,v reverses only the cross entry.

An equivalent inversion: signed measurements determine every mean-zero vertex signal x by x=MᵀMx/27. Centered unsigned measurements determine it by x=(UᵀUx)/21. Their two centered column spaces are not the same: after individual normalization, every canonical correlation is 3/√21=√(3/7), by the cross identity and KᵀK=27I−J.

## Exactly which whole directions can be erased?

Use the additive character e_ξ(x)=exp(2πi Tr(ξx)/3). Each direction contributes a translation-invariant Gram operator because its nine line rows are translates; the characters diagonalize it. For ξ≠0 there are four candidate directions with Tr(ξd)=0. Exactly one, dF3=ξ⁻¹F3, additionally has e_ξ trivial on P_d; Tr(1)=0 is why this point lies on that projective line. A row’s response is a difference or sum of two full coset sums. This gives the exact squared gain per direction:
```text
                                      signed M    unsigned U
Tr(ξd) nonzero                             0             0
dF3 = ξ⁻¹F3                                0            12
other three Tr(ξd)=0 directions            9             3
```
Indeed the coset sums vanish when the character is nontrivial on dF3. Otherwise each is three times a cube root of unity. When trivial on P_d they agree; when nontrivial on that plane they differ by a primitive cube root. Square the difference or sum and multiply by 9/27 for the nine translated rows and the input norm. The full gains are 27 and 21.

Consequently *any two* direction losses are safe for M, and *any three* for U, on mean-zero signals. Among the 286 three-direction omissions, exactly 13 break M. Among the 715 four-direction omissions, exactly 13 break U. The M failures are distinct triples, since they sit on distinct projective lines; the U failures are those thirteen entire lines. Each first failing omission erases one conjugate pair of additive characters, a real two-dimensional kernel. In general a direction deletion kills exactly the frequencies whose whole support is deleted. This does not concern Ramanujan and Fermat’s different channel of erasing point tags of an irreducible cubic.

## Archive transfers and limits

- July’s [character modes and order-seven reduction DAG](https://github.com/eliottcassidy2000/math/blob/50bef4f09720b4b6734b8694f4ae4f5601452f9c/07-reflections/the-recursion-modes-are-characters-and-the-reduction-dag-boxeph-S196.md): move the circulant character test from tournament adjacency to the nine translated rows in a single direction.
- August’s [order-668 certificate](https://github.com/eliottcassidy2000/math/blob/main/01-canon/theorems/THM-3393-hadamard-order-668-explicit-certificate.md): an exact Gram census is a useful independent check; here the *cross* census, rather than either ordinary distance census, is what reads the sign.
- October’s [Walecki wiring audit](https://github.com/eliottcassidy2000/math/blob/b37963747f8b897719b742ec5bcf539d317c0311/05-knowledge/results/session25_spectrum_wiring_20261021/session25-odd-girth-review/REVIEW.md): replace its directly computed edge-source/repair index by an explicit projective support index. The odd-girth construction does not transfer.

The 64-to-27 seam quotient is a separate marked map. These results give readout and deletion laws *after* choosing the affine Paley(27) model; no assertion that an individual tile flip preserves an arc, that the unrestricted #151 is solved, or that the Catalan equation follows.

## Replay

```js
// Run with Node.js (no dependencies): node check.js
const assert = require("node:assert/strict");
const F = Array.from({length:27},(_,i)=>i);
const enc = a => a[0]+3*a[1]+9*a[2];
const dec = a => [a%3,Math.floor(a/3)%3,Math.floor(a/9)];
const add = (a,b)=>enc(dec(a).map((x,i)=>(x+dec(b)[i])%3));
const neg = a=>enc(dec(a).map(x=>(3-x)%3));
function mul(a,b) {
  const z=Array(5).fill(0); a=dec(a); b=dec(b);
  for(let i=0;i<3;i++) for(let j=0;j<3;j++) z[i+j]+=a[i]*b[j];
  for(let j=4;j>=3;j--) {z[j-2]+=z[j]; z[j-3]+=z[j];}
  return enc(z.slice(0,3).map(x=>x%3));
}
const cube = a=>mul(mul(a,a),a);
const tr = a=>add(add(a,cube(a)),cube(cube(a)));
const squares = new Set(F.slice(1).map(a=>mul(a,a)));
const chi = a=> a===0?0:squares.has(a)?1:-1;
const D=[...squares].sort((a,b)=>a-b), rows=[], asg=[];
for(const d of D) {
  const seen=new Set();
  for(const r of F) {
    if(seen.has(r)) continue;
    const L=[r,add(r,d),add(r,neg(d))]; L.forEach(x=>seen.add(x));
    const row=F.map(c=>{
      const s=L.map(x=>chi(add(x,neg(c))));
      return s.every(x=>x===s[0])?s[0]:0;
    });
    if(r===0) asg.push(row);
    assert.equal(row.filter(x=>x===1).length,3);
    assert.equal(row.filter(x=>x===-1).length,3);
    rows.push(row);
  }
}
assert.equal(rows.length,117);
for(const u of F) for(const v of F) {
  let mm=0,uu=0,mu=0;
  for(const r of rows){mm+=r[u]*r[v];uu+=Math.abs(r[u]*r[v]);mu+=r[u]*Math.abs(r[v]);}
  assert.deepEqual([mm,uu,mu],[u===v?26:-1,u===v?26:5,-3*chi(add(v,neg(u)))+0]);
}
const triples=new Set(),quadruples=new Set();
for(const f of D){
  const s=[],u=[];
  for(let j=0;j<13;j++) {
    const d=D[j];
    const weights=[false,true].map(absolute=>{
      const a=[0,0,0];
      for(const x of F) a[tr(mul(f,x))]+=absolute?Math.abs(asg[j][x]):asg[j][x];
      const [A,B,C]=a;
      return (A*A+B*B+C*C-A*B-B*C-C*A)/3;
    });
    assert.deepEqual(weights,tr(mul(f,d))!==0?[0,0]:mul(f,d)===1||mul(f,d)===2?[0,12]:[9,3]);
    if(weights[0])s.push(j);
    if(weights[1])u.push(j);
  }
  assert.equal(s.length,3);assert.equal(u.length,4);
  triples.add(s.join(","));quadruples.add(u.join(","));
}
assert.equal(triples.size,13);assert.equal(quadruples.size,13);
console.log("117 lines, 729 ordered pairs, 169 direction-frequency pairs; exact.");
```
