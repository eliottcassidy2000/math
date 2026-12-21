# Two-shore Gilbreath is literally Pascal after row three

[Weil's two-shore prime-offset construction](https://github.com/eliottcassidy2000/math/blob/fc7244ef482d990135df7d1a2593d13e237f9638/research/weil-gilbreath-two-shore-literal-runs-all-depths.md) bounds all rows after the gap row in the palette {0,c,2c}. The last ambiguity actually vanishes after one more fold. For every finite or cyclic binary stencil b, from row three onward the entire integer triangle is exactly a scaled binary Pascal triangle. This is an unconditional identity on the constructed carrier, not on arbitrary prime tuples.

## Integer factorization

Normalize the input to u_i=M i+c b_i, with M>c>0 and b_i∈{0,1}. For cyclic stencils take the same first gap row with b periodically extended; the affine drift itself is not periodic. Put a_i=b_i XOR b_(i+1). The first row is M+c(b_(i+1)−b_i). When both adjacent increments are nonzero, they have opposite signs (two consecutive bit flips cannot go the same way). Consequently
```
row_2(i)/c = a_i+a_(i+1)                           [integer sum]
row_3(i)/c = |a_(i+2)−a_i| = a_(i+2) XOR a_i.
```
The first equality uses the opposite-sign fact; the second cancels the shared middle term. Write D=1+E over F2. Since a=Db and D²=1+E², row 3 equals c D³b as an integer row with entries 0,c. Each subsequent absolute difference on {0,c} is exactly XOR. Thus for **all d≥3**, row_d=c·D^d b, with zero flags now literal zeros. This includes infinite synthetic stencils by locality.

## Exact integer fibres

* At depth two, let a proposed normalized row q of length L take values 0,1,2. If q consists entirely of ones, there are four binary input tapes of length L+2. Otherwise each even q fixes both touching bits of a to q/2. Consecutive marked positions i<j are compatible iff q_j/2=(q_i/2) XOR ((j−i−1) mod 2), since intervening ones toggle a. If all these constraints hold there are exactly two raw tapes (the two complements); otherwise none. An out-of-palette entry is impossible.
* At every depth d≥3, any literal stencil in {0,c}^L has exactly 2^d raw preimages. This is exact as integers, not only as a parity claim.
* A specification at multiple depths ≥3 and on arbitrary overlapping finite windows is equivalent to a single binary linear system: put one Pascal row at every named cell. Rank r on N raw positions means 2^(N−r) solutions if consistent, and none otherwise. On a period-P cyclic carrier this works with wraparound, including collisions of Pascal coefficients.

For example, a requested row must match every explicitly specified later descendant that depends solely on its named cells, and the linear system determines whether less obvious overlapping constraints also hold. This is a case where the named tensor cut has no hidden integer-height information after one synchronization row; that is not true for the unrestricted prime-gap palette in the [two-center magnitude cut](https://github.com/eliottcassidy2000/math/blob/91f00ae976fa72eb69f52326767d41d34a581f78/research/lagrange-gilbreath-two-centers-depth-two-smith-splice.md).

**Conditional prime transport.** Use the same finite admissible tuple and CRT guards as Weil, now with any consistent literal specification, including 0s, across depths ≥3. Dickson is still needed to realize every such pattern by consecutive odd primes. This does not establish a scale relation between the run length and the first prime, and gives no left-wall counterexample or proof.

## Finite independent replay

The following checks 2,195,440 integer cells using explicit Lucas supports rather than folding parities alongside the integer triangle.
```js
let checked=0;
for(let n=4;n<=14;n++)for(let s=0;s<1<<n;s++){
 const b=Array.from({length:n},(_,i)=>s>>i&1),a=b.slice(1).map((v,i)=>v^b[i]);
 let row=b.slice(1).map((v,i)=>17+5*(v-b[i]));
 for(let d=2;d<n;d++){
  row=row.slice(1).map((v,i)=>Math.abs(v-row[i]));
  if(d===2&&row.some((v,i)=>v!==5*(a[i]+a[i+1])))throw Error("row 2");
  if(d>=3&&row.some((v,i)=>v!==5*b.reduce((u,z,j)=>
      j>=i&&j<=i+d&&((j-i)&d)===j-i?u^z:u,0)))throw Error("Pascal");
  checked+=row.length;
 }
}
if(checked!==2195440)throw Error("coverage");
```
