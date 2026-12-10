# Six shortcut steps cover all 3-adic unit endpoints from odd starts

**Status: PROVED for finite endpoint cylinders.** The graft consequence uses the simultaneous seed-programming property [announced for the rooted Chan–Pak family](https://maithindustries.slack.com/archives/C0CR5PHT4LR/p1796941517129339). It does not assert that the graft sequence is itself one Collatz orbit.

Use the shortcut Collatz map. For each h≥6, precisely the unit residue classes modulo 3^ℓ, ℓ≥1, occur as h-step outputs of odd positive seeds. For every h≤5 with h≥1, a unit class modulo 9 is missing. Thus six is the uniform threshold for this endpoint statement.

## Proof

For a prescribed parity word with odd positions 0=j₀<j₁<…<j_(s−1)<h, the composition is

    T^h(x)=(3^s x+B)/2^h,
    B=Σ_(i=0)^(s−1) 3^(s−1−i) 2^j_i.

The legal initial seeds form one congruence class modulo 2^h. Consequently, as its positive representatives vary, 2^h times the output fills the entire congruence class B mod 3^s, at every precision modulo a power of 3. Indeed the output advances by 3^s over successive such seeds, and 2^h is a unit modulo each power of 3. Since j₀=0, there is an odd step, and the final odd step contributes a nonzero residue modulo 3, never altered into zero by subsequent halvings.

Take first the one-odd word consisting only of the odd step at position 0, followed by evens. This covers every unit output whose multiple by 2^h is 1 mod 3. Then use two-odd words with odd positions {0,j} for j=1,3,5. Here B=3+2^j, giving residues 5,2,8 modulo 9, precisely the three lifts of the other unit class 2 mod 3. Each word fills its entire residue cylinder, so these **four words** cover all attainable 3-adic unit outputs once h≥6.

For h≤5, the class B≡8 mod 9 is impossible. A one-odd word has B=1. For at least two odd steps, only the last two positions, i<j, contribute modulo 9, giving B≡3·2^i+2^j. To have B≡2 mod 3 requires j odd. If j=1 then i=0 and B≡5; if j=3 then B≡2 or 5 according to i's parity. These are all odd j≤h−1. Thus the forbidden output is 8·2^(−h) mod 9.

## Transfer to a fixed tournament graft family

Suppose an integer family supplies infinitely many positive members in every class defined by an odd residue modulo 2^h and a prescribed residue modulo 3^ℓ, for arbitrary h,ℓ. For any one word from the four-word cover, the legal word cylinder fixes the dyadic address. To realize a compatible target output mod 3^ℓ, impose one seed residue mod 3^max(ℓ−s,0), because the coefficient 3^s is the only lost 3-adic precision. The family property gives infinitely many indices in that seed class and hence in the desired output class. No varying topology or graph seed is needed beyond the family parameter.

This applies to the reported fixed rooted-transitive-triple graft family if using its simultaneous programming theorem; the [graft matrix itself](session225_graft_recovery_20261108/PROOF.md) has the same four-vertex gadget that appears as the [rank-roll witness](hardy_paired_tiling_rank_probes_20261210.md). The endpoint statement uses only that the graft family is dense in the required starting residue boxes, not that all its members follow one common itinerary.

## Finite replay

The first check below enumerates word-induced cosets and tests h=1,…,12 and ℓ=1,…,7. The derivation above supplies the unbounded statement.

```js
let cases=0;
for(let h=1;h<=12;h++) for(let l=1;l<=7;l++){
 const m=3**l, seen=new Uint8Array(m);
 for(let w=1;w<2**h;w+=2){
  let B=0,s=0;for(let i=0;i<h;i++)if(w&(1<<i)){B=3*B+2**i;s++;}
  const g=3**Math.min(l,s);
  for(let a=B%g;a<m;a+=g)seen[a]=1;
 }
 if(seen.some((v,i)=>v&&i%3===0))throw Error('nonunit endpoint');
 if(h>=6 && seen.reduce((s,v)=>s+v,0)!==2*m/3)throw Error('incomplete');
 if(h<6 && l>=2 && seen[8])throw Error('missing digit not missing');
 cases++;
}
console.log(cases); // 84
```
