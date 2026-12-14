# Joint Frobenius unit lifts with several tame returns

The [single-comparison prolongation theorem](https://github.com/eliottcassidy2000/math/blob/a0ef009c0f5403db27d7cbfcfcd9e6375c15924c/research/nemenyi_frobenius_unit_lift_prolongation_smith_profile_20261214.md) counts which finite digits survive. Adding several marked clock returns gives a joint test: a group-relation obstruction first, then a sectorwise precision budget. This is not the same operator as the [single twisted pB return](https://github.com/eliottcassidy2000/math/blob/c3527b653c94a969655b5ff9742109a96e2a6963/research/rule90_profinite_frobenius_clock_integral_twists_and_jet_reads_20261214.md).

Let P be a finite abelian p-group of exponent p^h, A=O[P] unramified with residue size q, and σ apply arithmetic Frobenius to coefficients and multiply group indices by p. In addition let B_1,…,B_m be automorphisms of P generating a group G of order prime to p, not necessarily abelian. Fix ordinary integers b_j prime to p. Test jointly

    σ(U)=U^p,    B_j(U)=U^(b_j) for all j,

in the chart U≡1 mod p^t, t=1 for odd p and t=2 for p=2. The same result holds around any exact unit monomial solving all the comparisons, after division by that monomial.

**Relation obstruction.** If the proposed values b_j mod p do not define a character G→F_p^× on the given generators, there is only the trivial retained residue U=1 at every precision in the chart. This can occur even when every individual comparison admits many nontrivial residues.

**Compatible character.** Otherwise let χ:G→Z_p^× be its Teichmüller lift. Put

    c=min_j v_p(χ(B_j)−b_j),
    d_k=dim of the χ-sector of the augmentation ideal on p^k P.

Allow c=∞ when all exponents match exactly. At r≥h+t the number of residues at precision r that still lift jointly to r+k without changing those r digits is

    q^(d_k−d_c) if k<c,     1 if k≥c,

where d_∞=0. Equivalently d_k is the character-weighted fixed-point count

    (1/|G|) Σ_B χ(B)^(-1) ( |Fix(B on p^k P)| − 1 ).

This is an integer because it is the trace of an integral projector. At shallow precision r≥t replace d_k−d_c by
Σ_l (d_(l−1)−2d_l+d_(l+1)) min(r−t, max(min(l,c)−k,0)).
Thus adding the same return at a higher unit precision can shorten all survivor lengths even while leaving the group action and original Frobenius fixed.

## Proof

Pass to X=p^(−t)log U, reducing compatibly at each precision. The logarithm is an isometry in this chart, and the equations become σ(X)=pX and B_j X=b_j X, modulo p^(r−t).

A nonzero residue eigenvector for all B_j forces the proposed character: products act by the product of the prescribed scalars, inverses by their inverses, so every relation must evaluate to 1. If there is no such character, divide a putative finite nonzero solution by its smallest coefficient valuation and reduce mod p to get a contradiction. If χ exists, its projector |G|^(−1) Σ_B χ(B)^(-1) B is integral, commutes with σ, and preserves the lattice of each group power-image. On its complementary summand the simultaneous equations have no mod-p kernel. The same divide-and-reduce argument shows this summand vanishes modulo the target precision. On the χ-sector, each B equation is scalar, and jointly they impose p^c X=0. The augmentation summand (when present) still has σ−p invertible.

On the remaining sector, N[u_g]=u_(pg) is nilpotent. The image of N^k on this sector is the χ-projector applied to the augmentation lattice of p^kP: commuting with N gives equality, and the projector splits that lattice over Z_p. The restricted maps onto the successive image lattices are surjective, with free target and hence split as maps of Z_p-modules. Their kernels therefore reduce exactly, so the [integral chain-basis argument](https://github.com/eliottcassidy2000/math/blob/a0ef009c0f5403db27d7cbfcfcd9e6375c15924c/research/nemenyi_frobenius_unit_lift_prolongation_smith_profile_20261214.md#proof) works unchanged, now with chain ranks d_k. Arithmetic Frobenius on coefficients untwists along each chain. The σ−p equation on a chain of length l has one nonunit factor p^l, and all coordinate changes are integral and commute with the new condition p^c X=0. Its joint factor is therefore p^min(l,c). Count reductions from depth r+k as in the single-map theorem. At stable r, the exponent telescopes because max(min(l,c)−k,0)=max(l−k,0)−max(l−c,0) if k<c. This also gives the count without constructing any of the eigenbasis vectors.

## Low-carrier checks

* On the 25-element clock P={(x,y,z) in F_5³:x+y+z=0}, take the two adjacent transpositions. Individually each inverse exponent b=−1 leaves a space of negative rank 10 (it fixes 5 elements). Asking one transposition to invert and the other to act trivially blocks every finite residue in the chart except identity: the two generators are conjugate. Asking both to invert is compatible, but leaves only q²=25 at stable precision, since the sign rank of S_3 is 2, not 10.
* On P=C_9×C_3×C_3 at p=3, compare inversion on the first coordinate to inversion on the last two. Each involution fixes 9 elements and gives exactly 3^36 residues when b=−1. One extra digit leaves 3 in the first case and 1 in the second: the first involution acts nontrivially on 3P, the second fixes 3P pointwise. If b=2 instead, the mod-3 character is unchanged but c=v_3(−1−2)=1, cutting the first count to 3^35 and eliminating every nontrivial one-digit continuation. This distinguishes the clock action, the *chosen integer* in the comparison, and the length of the joint digit certificate.

```js
const P=Array.from({length:25},(_,i)=>[i%5,Math.floor(i/5), (10-i%5-Math.floor(i/5))%5]);
const perms=[[0,1,2,1],[0,2,1,-1],[1,0,2,-1],
             [1,2,0,1],[2,0,1,1],[2,1,0,-1]];
const fixed=perms.map(([a,b,c])=>P.filter(v=>v[a]===v[0]&&v[b]===v[1]&&v[c]===v[2]).length);
if(fixed[1]!==5||fixed[2]!==5||
   perms.reduce((s,v,i)=>s+v[3]*(fixed[i]-1),0)/6!==2)throw Error('S3 sectors');
const H=Array.from({length:81},(_,i)=>[i%9,Math.floor(i/9)%3,Math.floor(i/27)]);
const Q=H.filter(([a,b,c])=>a%3===0&&b===0&&c===0);
const dim=(A,test)=>(A.length-A.filter(test).length)/2;
const fix1=v=>v[0]===0,fix2=v=>v[1]===0&&v[2]===0;
if([dim(H,fix1),dim(H,fix2),dim(Q,fix1),dim(Q,fix2)].join()!=='36,36,1,0')
 throw Error('continuation fixture');
```

This supplies a genuinely joint finite compatibility dictionary: after retaining the actions, phase data must satisfy relations before residue arithmetic starts, and even compatible phases have a digit budget. It complements the [Chan–Pak sevenfold integral seam](https://github.com/eliottcassidy2000/math/blob/8d930f3dec93fa3ec178f14d6101ff3c4cdd088d/research/rule90_chanpak_sevenfold_frobenius_integral_seam_20261214.md) but does not realize a Hamilton-path count, prove the prime wall, or give absolute-shtuka descent.
