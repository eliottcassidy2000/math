# One terminal edge can recover a whole block of earlier Gilbreath inputs

The [unconditional odd-wall sign family and real-rank criterion](https://github.com/eliottcassidy2000/math/blob/210bbe1c05dfd0ebd1de23741026b839f12e4de5/research/gilbreath_unconditional_odd_wall_affine_cone_and_rank_gate_20261215.md) show why later ties can rescue an earlier edge with no tie. Here is a binary rank test for doing that without evaluating the signed integer coefficients of those ties.

Let the finite input be x_0,…,x_n, with the earlier x_0,…,x_(n−r) known and r final labels unknown. The signs of comparisons on the relevant cones are supplied, including the locations of ties. Depth d means the cell at the right endpoint after exactly d absolute-difference folds, so a tie at depth d means that cell is zero. Use any marked tie depths on this one edge. Form the binary matrix

```
B_(d,j) = binom(d,j) mod 2,   j=0,…,r−1,
```

with j measuring distance backward from the terminal label.

**If B has full column rank, those ties jointly determine all r labels over the reals**, among tapes consistent with the supplied signs in the marked cones. A full-rank minor is automatically odd as an integer determinant, so no separate integer determinant calculation is needed to certify its nonvanishing. This works even when some earlier terminal edges in this block have no tie, including after deliberately erasing their tie marks from the list used as equations. It does not work from bare tie positions alone if competing tapes can use different comparison signs in the cones.

**Proof.** Linearize each fold on the supplied sign chamber using the coefficient ±1 prescribed by the sign. At a marked zero choose either ±1 for that fold, since on the compatible chamber its input difference is zero and either expression agrees; one may independently make this choice at every tie. The resulting depth-d cell is an integer linear form, and the outer zero supplies its equation. Modulo 2, plus and minus both become plus. Iteration is Pascal convolution regardless of the chamber, with coefficients binom(d,j) from the right. Restriction to the unknown suffix leaves precisely B. Choosing r independent binary rows yields the odd integer determinant, and subtracting the same fixed earlier labels from right-hand sides gives uniqueness. One may instead choose an arbitrary known set of missing label addresses, using its exact offsets j as columns.

## Two useful explicit criteria

- For r=2^s, the vectors of r binomial coefficients depend only on d mod r. In order of residues 0,…,r−1 they form a unit lower triangular matrix (or use the subset condition (d AND j)=j). Thus full **binary** rank holds if and only if every depth residue occurs. The exact rank is the number of distinct depth residues, even with repetitions. In particular, two ties of opposite depth parity recover the last two labels.
- For any r, r consecutive tie depths suffice. In the polynomial model modulo 2 and X^r the rows are the coefficients of (1+X)^d. Shifting all r depths by the same start multiplies by the unit (1+X)^start, taking the triangular basis at depths 0,…,r−1 to another basis. For other depth sets, row reduction decides the binary criterion. Failure of binary rank is not failure of real rank: a nonzero even minor is still possible. At r=3, for instance, depths 0,1,3 suffice modulo 2 even though they are not consecutive (positive examples follow by shifting by one).

## Actual-prime replay, no infinite transfer

On prefixes through the prime 224743, only count widths r for which the unknown last r labels lie strictly after the five-label seed 2,3,5,7,11. This does not assume the wall equals 1; it computes the comparison board and records zeros. The following report counts when the **single** terminal edge has every residue class of tie depths modulo r.

| Width r | Passing / eligible prefixes | First passing final prime |
|---:|---:|---:|
| 2 | 19993 / 19995 | 17 |
| 4 | 19984 / 19993 | 23 |
| 8 | 19961 / 19989 | 107 |
| 16 | 19919 / 19981 | 239 |
| 32 | 19797 / 19965 | 733 |
| 64 | 19543 / 19933 | 1699 |

For width 2 only 31 and 71 miss this binary test. The comparisons themselves remain side information. This is not a compressed count of all required comparison signs, an infinite continuation, or a proof of the conjectured next wall value.

The [atlas Pascal mark-rank mechanism](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/pascal-quadratic-pulse-rank.md) uses parity to price overlapping marks; here the parity test certifies rank of the actual **integer** tie equations. It complements the [one-edge single-label pin](https://github.com/eliottcassidy2000/math/blob/25d1c86d18d15d0dce09e6fa5d17336c09db68e2/research/gilbreath_actual_terminal_prime_first_tie_pins_full_signs_20261215.md), and differs from the [terminal residue hardness test](https://github.com/eliottcassidy2000/math/blob/7463e3dd01adf0e83f8c00e118d9cbb1566ed353/research/gilbreath_terminal_tie_residue_ambiguity_subset_sum_20261215.md), where the corresponding sign chamber is not supplied.

```js
const P=[], B=new Uint8Array(250000), cap=20000;
for(let p=2;p<B.length;p++) if(!B[p]){P.push(p);for(let j=p*p;j<B.length;j+=p) B[j]=1;}
const row=new Int32Array(cap+1), first={};
const missing={};const widths=[2,4,8,16,32,64], counts=widths.map(()=>0), eligible=counts.slice();
for(let n=0;n<=cap;n++){
 let x=P[n],y=row[0];row[0]=x;let low=0,high=0;
 for(let d=1;d<=n;d++){let next=row[d],diff=x-y;x=diff<0?-diff:diff;if(!x){if(d&32)high|=1<<(d&31);else low|=1<<(d&31);}row[d]=x;y=next;}
 let mask=(BigInt(high>>>0)<<32n)|BigInt(low>>>0); for(let i=0;i<widths.length;i++){let r=widths[i];if(n<r+4)continue;eligible[i]++;let sub=0n;for(let j=0;j<64;j+=r)sub|=mask>>BigInt(j);let all=(1n<<BigInt(r))-1n;if((sub&all)!==all){(missing[r]??=[]).push(P[n]);continue;}counts[i]++;if(first[r]===undefined)first[r]=P[n];}
}
console.log({last:P[cap],counts,eligible,first,firstMiss:Object.fromEntries(Object.entries(missing).map(([r,v])=>[r,v.slice(0,6)]))});
```
