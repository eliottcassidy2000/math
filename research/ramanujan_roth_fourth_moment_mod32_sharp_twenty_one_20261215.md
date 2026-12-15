# Twenty-one is sharp when the dyadic fourth moment is read modulo 32

The [nine-input cubic basis and table-free three-variable lift](https://github.com/eliottcassidy2000/math/blob/55ba85fccd430ac764d26f21f095f0fbc520c313/research/ramanujan_roth_eight_slip_mixed_moments_table_free_lift_20261215.md) has a sharp next-precision extension. Write (Z,W,U,Q) for the first four power sums and ask for the first three exactly and the fourth modulo 32. The only universal congruences are common parity of Z,W,U and

    Q ≡ W+2(U−Z) mod 8.

**Every compatible request has a 21-input lift; twenty cannot suffice uniformly.** This continues the [17-slot result for the fourth moment mod 16](https://github.com/eliottcassidy2000/math/blob/9b86c1915b7873e4249bef277194c19422b8461f/research/roth_dyadic_moment_parity_bank_analytic_seed_and_nine_threshold_20261215.md), but invokes a different constraint at the new bit. It is a local moment statement; it is not a terminal Roth estimate or a claim about supplying additional slips.

## The next bit reads a named occupancy

For n odd entries, b entries congruent to 2 mod 4, and d entries congruent to 3 mod 4, retain the earlier seed constraints

    Z ≡ n+2b+2d mod 4,   W ≡ n+4b mod 8,   U ≡ n+2d mod 4,
    2U−W ≡ n−4(b+d) mod 16.

Now add

    Q ≡ n mod 16,   Q−2W ≡ −n+8b mod 32.

The last identity follows by evaluating z⁴−2z² at residues 0,1,2,3 mod 4, where its values mod 32 are 0,−1,8,−1; the expression is unchanged by replacing z with z+4, by the binomial expansion. This is a named occupancy, not a free extra cubic coefficient.

## Upper bound and exact obstruction

At length 21 pick n in 3,…,18 with n≡Q mod16. Each parity group has size ≥3 and at least one has size ≥11. Set
    
    b ≡ (Q−2W+n)/8 mod 4;
    d ≡ (n−2U+W)/4−b mod 4.
    
The numerators divide as displayed by compatibility and n≡Q mod16. The first equation fixes b mod2 to (Z−U)/2; it also forces W≡n+4b mod8. The second gives d≡(U−n)/2 mod2 by substitution. Thus all coarse seed conditions hold. Pick one count in each eligible range, b∈[0,21−n], d∈[0,n]. The larger parity group has a strictly interior choice for every residue class mod4 (take one of 1,2,3,4), so at least three residue classes are occupied. Use the three-variable lift from the earlier proof, retaining every variable's residue mod4. This gives the exact first three moments; the displayed identity for Q−2W then gives the desired fourth residue.

At length 20 the compatible target (Z,W,U,Q)=(2,6,4,18) has n=2 or n=18, since the fourth moment fixes n mod16. If n=2, the two formulas require b≡1,d≡3 mod4, so the odd group of size two cannot contain its required number of 3 mod4 entries. If n=18, they require b≡3 mod4, impossible in the even group of size two. All shorter runs pad to length 20 with zeros. This result does not assume mixed parity when ruling out smaller lengths.

## Replay and next test

Enumerating occupancies by the actual eight classes mod8 confirms 1,020 finite labels at 20 inputs and all 1,024 compatible ones at 21, for precision (mod 8,16,8,32). The proof above is exact in Z₂ for the first three coordinates. The next bit asks about Q mod64, so a fixed mod4 class packet may require more than the same three-variable lift; it cannot be treated as already free.

The [named moment atlas](https://github.com/eliottcassidy2000/abstract-structures/commit/a27cb05ead0953529ffc8da2b42e06c38c7b9acc) and [divided-jet composition atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/f520c5304bd99d2ab957ec6c452b1606902bb69b/abstract-concepts/divided-jet-composition-carry-and-outer-read.md) suggest retaining the next carry as a separate coordinate. The [marked-precision translation](https://github.com/eliottcassidy2000/translations/blob/9c4e9c73211b85a1acdc8a00aaa31c17f53b47d5/absolute-shtuka/heraclitus_split_budget_to_hermite_puncture_20261215.md) and the [problem docket](https://github.com/eliottcassidy2000/each-problem/tree/main/absolute-shtuka) separate control of such a coordinate from permission to construct it in the released rows.

```js
function audit(){
 const mod=(x,n)=>(x%n+n)%n;
 let states=new Set([0]),ans=[];
 for(let N=1;N<=21;N++){
   const next=new Set();
   for(const code of states){
    const [Z,W,U,Q]=[code>>12,(code>>8)&15,(code>>5)&7,code&31];
    for(let a=0;a<8;a++)next.add((((Z+a)&7)<<12)|(((W+a*a)&15)<<8)|(((U+a**3)&7)<<5)|((Q+a**4)&31));
   }
   states=next;
   if(N>=20)ans.push([N,states.size,states.has((2<<12)|(6<<8)|(4<<5)|18)]);
 }
 for(let Z=0;Z<8;Z++)for(let W=0;W<16;W++)for(let U=0;U<8;U++)for(let Q=0;Q<32;Q++){
   const ok=Z%2===W%2&&W%2===U%2&&mod(Q-W-2*(U-Z),8)===0;
   if(states.has((Z<<12)|(W<<8)|(U<<5)|Q)!==ok)throw Error([Z,W,U,Q]);
 }
 return ans;
}
console.log(audit());
```
