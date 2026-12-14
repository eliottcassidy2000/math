# Height six: a universal modular cluster fence and three births for an odd arrival

**Actual consecutive primes; an unconditional reduction, not an exclusion of every source 6.** Use [Hardy’s two-unit gate](https://github.com/eliottcassidy2000/math/blob/e7b8e2b5fa4951260f4d2d7339da3ac70227bcb6/research/hardy_gilbreath_two_unit_loss_mod_six_and_row_one_20261214.md), [Gauss’s exact gcd toll](https://github.com/eliottcassidy2000/math/blob/1fa790f1cf27346364f8b7eb8986648dcce4313d/research/gilbreath_forced_gcd_tolls_and_low_prime_origins_20261214.md), and the [first-failure right strip](https://github.com/eliottcassidy2000/math/blob/e66742deb5df4c5bc4284faa04eada42e350e3d8/research/gilbreath_first_even_failure_forces_rightmost_mod_three_strip_20261214.md). Row t denotes depth t in the normalized half-gap array from prime 3. A charge at row t takes the path from row t to row t+1.

## 1. A fence for every fixed-depth divisible row

Let J be any interval of actual prime gaps, ℓ any fixed prime, and b≥0 a fixed depth. Suppose the entire row b of the cone on J is divisible by ℓ. If J contains b consecutive half-gaps divisible by ℓ, then **every** original half-gap in J is divisible by ℓ. Indeed the preceding row is constant modulo ℓ, because all adjacent absolute differences are multiples of ℓ. The given consecutive divisible block furnishes a zero modulo ℓ somewhere in that row. It is therefore zero everywhere modulo ℓ. Repeat downward until the top. For b=0 the assertion simply restates the hypothesis. The modular argument does not treat the higher residue evolution as a linear cellular automaton.

Consequently such a cone cannot contain both b+1 consecutive primes in one fixed reduced class modulo 2ℓ and any prime in another reduced class. Such pairs of classes exist for every prime ℓ, including the two classes modulo 4 for ℓ=2. The [actual consecutive-prime short-interval cluster theorem](https://github.com/eliottcassidy2000/math/blob/72d3221de2a465545ffae92e95731591fd29508e/research/gilbreath_two_hot_boundaries_actual_primes_every_short_interval_20261214.md), using Maynard, supplies these markers in every sufficiently long short interval. In either reduced class the theorem can supply a fixed b+1 consecutive primes (or just a prime if b=0). Applying it separately to the two classes suffices; there is no need for independence. For a fixed b and ℓ, and any fixed a>7/12, the physical span of J ending below X, and also its number of half-gaps, are therefore O_(b,ℓ,a)(X^a). Use a short interval beginning at the left prime in J, or at the fixed threshold if that left prime is bounded. If the physical span is larger than the claimed bound, both markers fit.

Applied to a zero-charge plateau of height h≥2 entered at fixed row b and ending at row s, the row-gcd identity restricted to its physical subcone forces the row-b entries in that subcone to be divisible by h. Use any fixed prime divisor ℓ of h. Thus the plateau can last at most to row O(X^a) when h and b are fixed. The constant is **not uniform in b**; this does not bound a second plateau entered at an unbounded row.

## 2. Closing 6→4 without a finite wall scan

Hardy’s two-unit opening must be (6,6,1) up to reversal, with charges 1,0,…,0,1. The height-5 plateau forces its row-one entries divisible by 5, so every top half-gap in that support is 1 mod 5, as the opening shows. Four such gaps make five consecutive primes exhaust the residues mod 5 unless the block contains a prime ≤5. If a four-gap support contains prime 3 or 5, it contains the actual gap 7→11, whose half-gap 2 is not 1 mod 5. Thus the last toll row is at most two. It is also at least two, by the anchored gcd-one row two. After that charge all rows of the full apex cone have gcd 4. But the actual wall at depth three is 1, from (1,1,2,1), and at smaller depths it is binary. This proves the all-depth exclusion of 6→4; [Ramanujan](https://github.com/eliottcassidy2000/math/blob/3c3bfbc5474828a6371f85e951eed42a99cf68ca/research/ramanujan_gilbreath_two_toll_wheel_and_two_billion_scan.md) and [Riemann](https://github.com/eliottcassidy2000/math/blob/fe09d92936329af061705d9665e653515912ac0a/research/gilbreath_two_tolls_bertrand_removes_small_prime_exception_20261214.md) concurrently give broader two-toll screens. The same mod-5 argument bounds the first plateau after a height-6 source pays just one unit, whenever that plateau is indeed required to last that long.

## 3. Three births of the height-4 bridge in 6→3

The anchored depth-seven wall value is 1, checked from eight actual half-gaps, and every shallower wall cell is binary. Thus for an orange target at depth at least eight one positive charge must occur at row seven or later: a zero-charge tail from row seven would make its whole row divisible by the arrival height. For 6→3 the total bill is three. The first charge is positive. It must be 1 or 2 to reserve the late charge.

- **Charge 2 first.** It enters height 4 at row one. Every other charge before the final 1 is zero. The zero second charge forces the triple (6,6,2) up to reversal: repeating 2 would exhaust the residues of the three primes mod 3, and the anchor is not an exception.
- **Charges 1,1 first.** Height 4 begins at row two. With opening (6,1), the second sibling of height 1 allows (6,1,2), (5,6,1), or (7,6,1). The last fails the mod-3 wheel, giving just the first two and their reversals.
- **Charges 1,0 first.** The opening triple is (6,6,1) up to reversal; consecutive twin steps elsewhere are forbidden mod 3. While the chosen height stays 5, the mod-5 fence from §2 forces its next charge at row two. It cannot be 2, because that would complete the bill at row two and contradict the depth-seven anchor. It is 1, entering height 4 at row three. The fourth gap is 5 or 7 at either end from the condition that the depth-two skipped sibling is 1; a 7 at either end fails mod 3. This gives (5,6,6,1) or (6,6,1,5) up to reversal.

These are necessary local starts of the bridge, not sufficient prime-wheel conditions for the full path. All five listed starter types do occur on finite actual consecutive-prime blocks; replay below gives witnesses. The height-4 plateau ends at some row r with the final charge 1. It has entered at one of the **fixed depths one, two, or three**, so §1 with ℓ=2 gives r=O_a(X^a) for any a>7/12 at endpoint prime X.

## 4. What this says about the two remaining height-six arrivals

Suppose an arrival 6→3 is the **first** orange wall cell, at depth d. Once the last charge at r has occurred, every later row in the full wall cone is divisible by 3 by the gcd identity. Hence depths r+1 through d−1 have wall value 0 (they are binary) and depth d has value 3. The first dyadic P≥r+1 is sublinear, with P=O_a(X^a), and the actual half-gap parity first differs from its shift by P at offset exactly d−P: the earliest nonzero entry of row P propagates along its left edge at exactly that delay. This is the same anchored mismatch problem as for height five, but on the **odd renewal** edge of the blackout rather than inside it. In particular a uniform polynomial mismatch bound with exponent A<12/7 would exclude all sufficiently late height-six first failures of arrival height 3; so would [Gauss’s conditional polylogarithmic mismatch bound](https://github.com/eliottcassidy2000/math/blob/07baa37b3a4fc67a4e77a36c522c52d2ec6fdee2/research/gilbreath_mod4_rh_polylogarithmic_anchored_mismatch_20261214.md) under RH for the mod-4 character. No unconditional growing-scale mismatch estimate is assumed.

For a first failure 6→2 the right strip forces its *last* charge to be 1 from height 3. If the path never visits height 4, it enters that height-3 bridge directly from 6 by an initial charge 3, or from height 5 after the initial 1 and one charge 2. In the first case the bridge begins at row one. In the second case 5 must be left by row two using the same mod-5 fence, so the bridge begins no later than row three. The mod-3 instance of §1 forces the final charge sublinear for both direct profiles. The first-failure parity is then an all-white tail strictly *before* the first dyadic mismatch. Routes which also visit height 4 may enter the height-3 phase at an unbounded row and are not covered by the fixed-depth fence. This is the unsolved branch of the height-six reduction even if the uniform mismatch bound is granted.

## Subsequent companion results and a nested constraint on 6→2 via 4

For the odd arrival, [Ramanujan’s nested-period result](https://github.com/eliottcassidy2000/math/blob/ec5d96118d65c3f474006d4674e487b52c8e5778/research/ramanujan_gilbreath_odd_first_failure_nested_period_obstruction.md) independently excludes sufficiently late first failures unconditionally; [Hardy’s finite anchored Lucas witness](https://github.com/eliottcassidy2000/math/blob/8f13c48affb58206fa9324817366eefd76a6fb91/research/hardy_gilbreath_height_six_cannot_supply_odd_first_failure_20261214.md) then excludes every odd first failure from a height-6 source. So the conditional remark for 6→3 above is not the strongest result. Hardy’s odd-termination witness does not automatically apply to an even terminal 2.

One consequence of Ramanujan's nested argument **does** transfer to the remaining route through height 4. Let s be the last black depth of an even first failure 6→2. Let r be the row of the preceding 4→3 payment, so that the height-3 phase begins at row r+1. The height-4 phase starts by row b≤3, by the same mod-5 cap, and is constant up to row r. The top half-gap parity block supporting that row-r site consequently has period dividing 4: its row b is entirely even, and Δ^4=1+shift^4. This is a block of r+1 top half-gaps inside the terminal support of the row-s site. Meanwhile the full prefix ending at the even target has period P, the first power of two ≥s+1, by the all-white sweep after s. Translate the period-four block by a multiple of P into the first 2P top sites without changing it. If 2P already exceeds the full prefix length, the original block is itself in those first 2P sites and no translation is needed. Any fixed period-four block in the first 2P **actual** gaps has length O_θ(P^θ) for each θ>7/12: it cannot contain both four adjacent zeros (five same-class consecutive primes mod 4) and a nonzero gap bit (a switch somewhere between those primes and an opposite-class prime). The same short-interval cluster theorem forces both on any sufficiently long such block. Thus
```
r = O_θ((s+1)^θ),  7/12 < θ < 1.
```
This inequality is unconditional, even if s itself is comparable to the endpoint depth. It places the unresolved height-3 entrance sublinearly in the last odd depth, but gives no uniform bound on that entrance row. The fixed-depth mod-3 fence in §1 cannot be applied to it with a constant independent of s.

## Archive draws and finite check

- [Tournament enumeration](https://github.com/eliottcassidy2000/math/blob/e9190febcc1b36ac4eeb991e6f821a4f6959835c/03-artifacts/tournament-enumeration-challenge.tex) separates a fixed labeled slice from an infinite catalog; the modular fence operates on the actual labeled input interval before counting witnesses.
- [The half-and-plus-one monoid](https://github.com/eliottcassidy2000/math/blob/810ac190d192d9a73245deb4451d285e5005bee9/01-canon/theorems/THM-1885-the-half-and-plus-one-monoid-is-baumslag-solitar.md) makes the order of shifts and dilations part of the model. The mismatch test likewise uses the named period and its first failure, not only a count of marks.
- [Guarded unit switches](https://github.com/eliottcassidy2000/math/blob/4f82dd7a0bb32703e96e6281a858c41639427f43/05-knowledge/results/chanpak_guarded_ternary_packing_20261123/UNIT-SWITCH.md) preserve four continuation reads while changing an exact count. Here a change of entry row likewise cannot be ignored just because the plateau height and final parity agree.

```js
function replay(L=2000000){
 const c=new Uint8Array(L+1),p=[];
 for(let i=2;i<=L;i++)if(!c[i]){if(i>2)p.push(i);if(i*i<=L)for(let j=i*i;j<=L;j+=i)c[j]=1;}
 const g=p.slice(1).map((x,i)=>(x-p[i])/2), starter=[[6,6,2],[6,1,2],[5,6,1],[5,6,6,1],[6,6,1,5]];
 const witness=starter.map(z=>{let idx=-1,orient;for(let i=0;i+z.length<=g.length;i++){
  const a=g.slice(i,i+z.length);
  if(z.every((x,j)=>x===a[j])){idx=i;orient="forward";break;}
  if(z.every((x,j)=>x===a.at(-1-j))){idx=i;orient="reflected";break;}
 }return [z,orient,idx>=0?p.slice(idx,idx+z.length+1):null];});
 let a=g.slice(0,8),wall=[];while(a.length){wall.push(a[0]);a=a.slice(1).map((x,i)=>Math.abs(x-a[i]));}
 return {witness,wall};
}
const q=replay();
if(q.wall.join()!=="1,0,1,1,1,1,1,1"||q.witness.some(w=>!w[2]))throw Error(q);
console.log(q);
```
