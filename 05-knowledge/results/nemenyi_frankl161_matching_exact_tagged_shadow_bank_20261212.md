# Exact local shadow tables for the remaining Frankl matching case

**Proved as a certificate for a relaxation.** In the split/both-vary Frankl 161 four-active matching case, the cost of the forced x-bearing shadows of any one bank of x-free rows can be read from just **three seven-bit masks**, one for each nonempty witness tag. This gives an exact sharp *local* capacity table, with any already-paid shell or basis rows subtracted by set difference. It does not exclude the full remaining matching case or raise the proposed 161 lower bound.

The starting inputs are the [original lift budget](https://github.com/eliottcassidy2000/math/blob/298b52b472247247cb3f32ed788a30d35e130daa/05-knowledge/results/frankl161_original_lift_budget_five_active_exclusion_erdos_20261211.md), [the split witness absorbers](frankl161_split_witness_absorbers_erdos_20261211.md), and [the two-nonempty-bank frontier](nemenyi_frankl161_matching_one_clean_bank_forces_two_20261212.md). In particular the x-bearing family H contains all witness tags on each of the two matching edges and their union, at tight trace 00 and empty inactive trace. A row in L bearing a witness and a full matching edge lies above one of these H rows, hence is one of the three tagged complete x-edge bases. Remove these three exceptions before applying the bank calculation and account for them separately.

## Exact masks within a bank

Fix one inactive trace J and one tight trace t on y,z. Write \(h=|J|+|t|\). The two matching slots are labeled by their selected endpoint subsets \(\ell,r\in\{0,1,2,3\}\), with 3 denoting a full edge. A witness tag \(w\in\{0,1,2,3\}\) denotes a subset of the two witnesses. The local row is admissible in the relaxation when \(|\ell|+|r|+|w|+h\ge4\) and, for \(w\ne0\), neither matching slot is full. The optional empty row at \(h=0,w=0\) is not included in the table.

Joining with a matching edge or both edges creates only the masks
\[
 T=(3,3),\quad (\ell,3),\quad (3,r),
\]
with duplicates dropped. Here \(T\) is always present, and there are just three further options per side, so there are seven possible masks altogether. Denote this set of required masks by \(S(\ell,r)\). All these H shadows have the **same** tight trace and inactive trace as their L source; only the matching mask and witness tag change. A source of tag 0 requires its masks in each of shadow tags 1,2,3. A source of tag 1 requires them in tags 1,3, one of tag 2 requires them in 2,3, and one of tag 3 requires them only in tag 3. These follow by taking the union of its tag with each of the three pre-paid witness tags at the 00 edges.

Choose a possible shadow set \(U,V,W\) for tags 1,2,3 respectively. Each is either empty or contains T. For every tag the admissible source list is now rectangular in \(\ell,r\) before its minimum-rank test: a nonfull \(\ell\) is allowed iff \((\ell,3)\) is present, and analogously for r. Tag 0 uses \(U\cap V\cap W\), tag 1 uses \(U\cap W\), tag 2 uses \(V\cap W\), tag 3 uses W. The rank cutoff and witness restriction are applied separately to each list. Thus the maximum from a given triple is simply the sum of the list sizes, or the sum of its positive scores if rows have assigned signed weights. Conversely every set of admissible sources is counted by its own shadow union in one of these triples. Saturating the lists proves exactness in the local relaxation; extra union-closure equations in the genuine family are deliberately not asserted.

There are only \(65^3\) triples. If the paid H masks in this bank have tag sets \(U_0,V_0,W_0\), their exact extra price is \(|U\setminus U_0|+|V\setminus V_0|+|W\setminus W_0|\). The price is additive across physical banks, so it can be convolved with a global unpaid-row budget without counting the same slot twice. It is also valid to enforce all four marked degree equalities through signed prices before taking each local maximum.

## Illustrative exact upper capacities, before shell discounts

Entries are the largest source bank size for the given maximum number of forced shadow rows. The h=4 row also applies for all h≥4.

| h | 3 | 6 | 9 | 12 | 15 | 18 | 21 |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 0 | 1 | 4 | 5 | 5 | 5 | 5 | 5 |
| 1 | 1 | 6 | 9 | 12 | 17 | 21 | 21 |
| 2 | 1 | 6 | 10 | 13 | 21 | 28 | 36 |
| 3 | 1 | 6 | 10 | 13 | 21 | 30 | 42 |
| ≥4 | 1 | 6 | 10 | 13 | 21 | 30 | 43 |

For example, 40 source rows in a single otherwise-unpaid bank need all 21 shadows, even if the bank has arbitrarily large exterior rank. The three witness exceptions and the optional empty row must never be added anew at each physical bank. The next use is to combine these tables with actual y/z-basis traces and the signed degree budgets; using only these independent banks does not yet prove an 80-row contradiction.

## Exact replay of all budgets

In the code, the states 0,1,2,3 are literal two-bit endpoint or witness masks. The rank offset h is the number of already-present tight and inactive coordinates.

```js

const masks=[0,...Array.from({length:64},(_,i)=>i|64)];
const pop=x=>{let s=0;for(;x;x&=x-1)s++;return s;};
const req=(l,r)=>64|(l<3?1<<l:0)|(r<3?1<<(3+r):0);
function table(h){
 const C=Array.from({length:4},(_,w)=>Array(128).fill(0));
 for(let w=0;w<4;w++)for(let M=0;M<128;M++)for(let l=0;l<4;l++)for(let r=0;r<4;r++){
  if(w&&(l===3||r===3))continue;
  if(pop(l)+pop(r)+pop(w)+h<4)continue;
  const v=req(l,r);if((v&M)===v)C[w][M]++;
 }
 const T=Array(22).fill(0), witness=Array(22).fill(null);
 for(const U of masks)for(const V of masks)for(const W of masks){
  const cost=pop(U)+pop(V)+pop(W), vals=[C[0][U&V&W],C[1][U&W],C[2][V&W],C[3][W]],n=vals.reduce((x,y)=>x+y);
  if(n>T[cost]){T[cost]=n;witness[cost]=vals;}
 }
 for(let j=1;j<22;j++)if(T[j]<T[j-1])T[j]=T[j-1];
 return T;
}
return [0,1,2,3,4].map(table);
```
