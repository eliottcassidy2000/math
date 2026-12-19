# Commuting mirrors never give a prime quotient in the interacting two-shore core

This complements [the arbitrary-group converse fold](https://github.com/eliottcassidy2000/math/blob/831a716d0d68ac37f3315d32fe2a67f81594d460/research/chan-pak-converse-folding-arbitrary-tournament-symmetry.md) and [the inverting-mirror census](https://github.com/eliottcassidy2000/math/blob/aae5431980f65e9b986a47edd57d16b49025829f/research/chan-pak-sevenfold-mirror-spectrum-all-cross-masks.md). For an interacting fourteen-vertex tournament with two cyclic seven-orbits, a mirror that **commutes** with rotation is possible, but its normalized Hamilton count H/7 is never prime. In contrast, both self-converse prime witnesses in the fourteen-vertex census have a mirror that **inverts** rotation. Their signed symmetry groups are dihedral, not cyclic of order fourteen.

## Which charts implement the commuting mirror?

An anti-involution that commutes with a named order-seven rotation cannot keep a shore: its restriction there would be a translation, and an involutive translation of seven points is trivial. Thus it swaps shores. Choose the relative origin so that it takes A_i to B_i and vice versa. With this choice, the two skew masks are opposite and the cross mask is symmetric under negation. Conversely those two conditions give the commuting anti-involution directly.

Consequently one may filter the [288 marked core charts](https://github.com/eliottcassidy2000/math/blob/a0e0fbb30ca593d30c303e7f3a1a4ee8d104f74e/research/chan-pak-sevenfold-two-moving-orbits-global-threshold.md) by opposite skew masks and the existence of a symmetry axis of the cross mask (the test is M(d)=M(2t−d) for some t). This retains 28 marked charts. They have ten distinct normalized counts, all composite:
```
interval shore                 Paley shore
 676399 = 233·2903               679023 = 3·226341
2186303 = 7·312329              2178979 = 11·198089
2159811 = 3·719937              3536499 = 3·1178833
3505731 = 3·1168577
2156131 = 379·5689
3520215 = 5·704043
3520955 = 5·704191
```
This is confined to the fourteen-vertex cores, not to arbitrary larger witnesses.

A concrete commuting example has interval skew masks {1,2,3} and {4,5,6} with singleton cross mask {0}. Here H/7=676399, and the full ordinary automorphism group is C7: the two remaining factors 233,2903 of H/7 are prime and cannot divide a permutation group on fourteen vertices. The signed group is therefore C14. Its half-mask fold has 1813 literally fixed paths but only **259** rotation-classes fixed under converse: division by seven is necessary. This gives 338070 opposite pairs. It contrasts directly with the inverting Paley mirror, where no such division is needed.

## A symmetry module, not just an orbit count

For any odd-order group G acting by ordinary tournament automorphisms and normalized by an anti-involution α, let K=G⋊C2 act on paths, with the mirror β including reversal of path order. Write H for the total count, F for the literal fixed count for β, and c=|C_G(α)|. The full complex permutation module is
```
C[paths] ≅ ((H/|G|−F/c)/2) C[K]  ⊕  (F/c) Ind_<β>^K(1).
```
Indeed the signed stabilizer is either trivial or a conjugate of <β>, because the ordinary action is free and all involutions are Sylow 2 subgroups. In particular an irreducible character χ has multiplicity Hχ(1)/(2|G|)+Fχ(β)/(2c). In the cyclic commuting example, rotation-character frequencies are all 338329 in the mirror-even half and 338070 in the mirror-odd half. In the dihedral case the two-dimensional characters have χ(β)=0, so each retains multiplicity H/7; the imbalance appears only in the two one-dimensional components. This distinction is invisible to the unmarked Hamilton count.

## Replay

Use the `all` chart output from the linked global-threshold replay. Reflect around t to test the symmetry axis. The block below checks both the counts and the commuting example, using the same half-mask DP as the inverting census, but pairing A_i with B_i instead of B_(-i).

```js
const V=new Set,wanted=[676399,679023,2156131,2159811,2178979,2186303,3505731,3520215,3520955,3536499];
const mod=x=>(x%7+7)%7; let live=0;
for(const [L,R,M,h] of all){
 if(L.map(x=>7-x).sort().join()!=R.slice().sort().join())continue;
 if(!Array.from({length:7},(_,t)=>t).some(t=>Array.from({length:7},(_,i)=>i).every(i=>(M>>i&1)===(M>>mod(2*t-i)&1))))continue;
 live++;V.add(h);
}
if(live!==28||[...V].sort((a,b)=>a-b).join()!==wanted.join())throw Error("chart census");
function fold(S,M){const n=7,F=127,D=new Uint32Array(128*14),sel=i=>M&1;
function arc(i,x,j,y){if(x===y)return S.includes((x?i-j+7:j-i+7)%7);const v=(M>>((j-i+7)%7))&1;return x?!v:!!v;}
for(let i=0;i<n;i++)for(let x=0;x<2;x++)D[(1<<i)*14+2*i+x]=1;
for(let s=1;s<=F;s++)for(let i=0;i<n;i++)if(s>>i&1)for(let x=0;x<2;x++){
 const q=D[s*14+2*i+x];if(q)for(let j=0;j<n;j++)if(!(s>>j&1))for(let y=0;y<2;y++)if(arc(i,x,j,y))D[(s|1<<j)*14+2*j+y]+=q;}
let z=0;for(let i=0;i<n;i++)z+=D[F*14+2*i+(1-sel(i))];return z;}

if(fold([1,2,3],1)!==1813)throw Error("commuting fold");
```
