# Nine entries remove every mixed-parity obstruction except common parity

The [table-free three-marked-variable chart](https://github.com/eliottcassidy2000/math/blob/3e71256ac4e01b354919a6247a84675b4b271654/research/roth-eight-dyadic-slips-table-free-marked-moment-charts-20261215.md) works with any number of frozen entries. Let Z,W,U denote the first three power sums, and write I=2U−4Z+W. The label is (Z mod 4,W mod 8,I mod 16). Then for any N≥9, **every triple in Z₂³ with Z≡W≡U mod 2 has an N-entry realization containing both parities**. Nine is minimal. In fact every mixed label already has a three-distinct-residue seed at N=6,7,8, but not N=5.

The necessary parity constraints admit exactly 64 labels: for each W mod 8 there are two Z mod 4 choices, and I mod 16 has four choices because I≡2Z−4Z+W mod 4. Each compatible label is a full normalized moment coset. A seed with at least three distinct residues mod 4 realizes that entire coset by the three-marked-variable lift in the linked theorem (the Jacobian depends only on which three entries move, not on N). At N=9 every one of the 64 labels has such a seed. Adding zero entries gives the same claim at every larger width. At N≤8 there are fewer labels, so at least one parity-compatible 2-adic target cannot have a mixed realization; no all-same-parity solution can be converted by the mixed chart at that width.

Here is the complete finite certificate. It enumerates just the multiplicities of the four residues mod 4, at most 220 patterns up to width nine, not any list of jets mod 32. A representative may be read directly off the counts.

```js
const expected = [[12,4],[23,13],[32,28],[40,40],[48,48],[56,56],[64,64]];
for(let N=3;N<=9;N++){
  const labels=new Map();
  for(let n=1;n<N;n++)for(let b=0;b<=N-n;b++)for(let d=0;d<=n;d++){
    // Counts of residues 0,1,2,3 are N-n-b, n-d, b, d.
    const key=[(n+2*b+2*d)%4,(n+4*b)%8,
                ((-n+12*b+4*d)%16+16)%16].join(",");
    const r=+(b>0)+ +(d>0)+ +(b<N-n)+ +(d<n);
    labels.set(key,Math.max(labels.get(key)||0,r));
  }
  if([labels.size,[...labels.values()].filter(r=>r>=3).length].join()
       !==expected[N-3].join())throw Error(String(N));
}
```

At width 2, at most four residue seeds can use both parities, so saturation there is impossible too. This sharp threshold is for all targets of the abstract moment map, not a statement that the Roth admissibility rows have nine free slips. For an unequal-precision request at N≥9 it suffices to check whether the specified low bits have compatible parity. The [three named moment lifts](https://github.com/eliottcassidy2000/abstract-structures/blob/cc715e0a8ab0b0524c61f978991eca416e127e5d/abstract-concepts/residue-label-with-three-marked-moment-lifts.md), [filtered grid translation](https://github.com/eliottcassidy2000/translations/blob/main/absolute-shtuka/witt-affine-congruence-grid-filtered-rank.md), and [absolute-shtuka docket](https://github.com/eliottcassidy2000/each-problem/tree/main/absolute-shtuka) organize this distinction. The [9 ledger](https://github.com/eliottcassidy2000/numerology/tree/main/9) is an independent archive cue.
