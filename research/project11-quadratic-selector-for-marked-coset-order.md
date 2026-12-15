# A quadratic, not cubic, selector for ordering three marked Witt cosets

[Euler’s symmetric selector](https://github.com/eliottcassidy2000/absolute-shtuka/blob/3c2e6190a8a854bf9a42cc00d52175e1cf620213/notes/project11-three-coset-symmetric-read-selector.md) chooses an orientation row from the centered cubic product. The same task needs **only the quadratic coefficient at its first normalized digit** if the backup slope can depend on the prime. For collision depth t this lowers the symmetric coefficient precision from 3t+1 to 2t+1. The chosen linear row still reads the order at exactly the [closest-pair depth plus one](https://github.com/eliottcassidy2000/math/blob/bc7564f44ee800d3c44c5dc59427fa058400c9c3/research/project11-marked-three-coset-optimal-order-bank.md).

## Read the square class of one unordered coefficient

For names N₁,N₂,N₃ write S=ΣN_i, E=Σ_{i<j}N_iN_j, and U=E−S²/3. Put t=min v_p(N_i−N_j), and `u=U/p^(2t) mod p`, the second elementary coefficient of the centered, normalized names. We use `L_λ=N₂+λN₃` with λ neither zero nor one. For every p≥11 choose any backup λ with

    χ(3(λ²−λ+1)) = −1,

where χ is the quadratic character. For p=7 use λ=3, for which the same expression is zero. Read only whether −u is a **nonzero square**. If yes use L_λ; otherwise use L₂. This is exact even if a pair of normalized residues coincides; such a pair makes neither row lose an order comparison.

Here is the shape calculation behind it. A transposition cannot cancel because the three row weights are distinct. At the first digit of any problematic 3-cycle among three distinct residues, the cyclic difference direction must be proportional (up to permutation) to (1−λ,λ,−1). Solving these differences and centering gives the unique failure shape up to scale and permutation:

    (2−λ, 2λ−1, −λ−1).

Its quadratic invariant is −u in the square class of 3(λ²−λ+1), including the zero class. In particular L₂ only fails on the nonzero-square class (arithmetic progressions). The chosen backup can only fail on a disjoint class, so the selector works. When two residues coincide, a 3-cycle has one zero difference and reduces to a transposition direction at that digit, already covered.

There is always an admissible backup for p≥11. The complete sum of χ(3(λ²−λ+1)) over the field is −χ(3), by completing the square in a nondegenerate quadratic. Explicitly, for A≠0 the equation z²−y²=A has p−1 solutions by factoring (z−y)(z+y), giving Σ_yχ(y²+A)=−1. Let Z=1+χ(−3) be the number of zeros of λ²−λ+1. The number of usable backup slopes is

    (p−Z+χ(3))/2 − 2·[χ(3)=−1],

after removing 0 and 1. This is positive for p≥11. At p=7 it is zero, while λ=3 has the zero class and suffices using the normalized u.

## Which mark is indispensable?

**For the original pair L₂,L₃ at p≥11**, u alone distinguishes their failure classes exactly when χ(21)=−1. If χ(21)=1, take a centered arithmetic progression and a scaled copy of (−1,5,−4) with scale a square root of 1/21 relative to the progression. They have exactly the same second coefficient, common mean and common collision depth, but require opposite orientation rows. Thus the original pair may really need Euler’s cubic bit; changing the backup avoids it. For any prime-specific pair constructed above, precision only p^(2t) in U likewise cannot discriminate: both kinds of failure shapes reduce to zero at that precision and can be lifted with the same center and scale. The first normalized quadratic digit is enough and is sharp for selecting between those rows.

**Unknown t at p≥11.** A normalized collision depth is not required if the square class of the full U is available. In either failure class U has valuation exactly 2t and nonzero normalized residue, so the square class of −U itself decides. If a bound s≥t is known and U vanishes through precision p^(2s+1), use L₂; then its failure shape is excluded. The outcome on triples outside both failure classes is immaterial.

**Unknown t at p=7.** The scale qualification is real. At p=7 all possible backup slopes with distinct weights have either square or zero normalized class. Fix a common mean 1 and the exact invariant U=−7⁴. For a row with square failure class, use its failure shape at scale 7² and scale by a square root of the required unit ratio. For a row with zero failure class, normalize at scale 7 instead. Its residue shape is nonzero and isotropic for the centered quadratic form. Lift that pattern to normalized U=−7² by varying a centered coordinate with nonzero derivative; the quadratic form is nonsingular at every nonzero isotropic vector because p>3. This keeps the failure direction, realizes the same exact U, and all original names are units. Rows with repeated weights already lose a transposition. Therefore even a bank of fixed linear rows with arbitrary choice depending only on S,U cannot uniformly attain optimal precision at p=7 when t is hidden. Supplying t repairs it by the previous selector.

These selections occur downstream of the equalizer: they neither change which factors are coprime nor alter any membership mark. They quantify what side information an actual source comparison would need; they do not show that the intact selector provides the symmetric marks at these precisions.

## Archive draws

- [Quadratic-character pre-reset holonomy](https://github.com/eliottcassidy2000/math/blob/46b1ba2e0efcedce5386a57049b37a02a5a54e1c/04-computation/quadratic_character_pre_reset_holonomy_thm3188.py) keeps a character-sensitive orientation certificate instead of a naked period. Here the character of a centered coefficient chooses the row.
- [Ogg levels, square-sum, and the 7/21 boundary](https://github.com/eliottcassidy2000/math/blob/46b1ba2e0efcedce5386a57049b37a02a5a54e1c/05-knowledge/results/monster_levels_square_sum_7_21_20261022.md) distinguishes a structural map from a shared numeral. The 21 here is computed as a quadratic invariant of the actual L₃ cancellation shape; its factor 7 is precisely why the rule changes at p=7.
- [The conic resolvent’s unique cubic character](https://github.com/eliottcassidy2000/math/blob/46b1ba2e0efcedce5386a57049b37a02a5a54e1c/01-canon/theorems/THM-3935-linear-conic-resolvent-class-group-unique-cubic-character.md) uses a quadratic carrier to constrain a cubic choice. Here the quadratic mark only selects a legal orientation read and does not claim to recover the cubic order by itself.

## Exact replay

The selector passed all 750,186 distinct residue triples for the primes 7 through 97, and the slope count was checked in each field. Repeated-residue cases follow directly from the transposition-direction proof.

```js
function selectCheck(){
 const ps=[7,11,13,17,19,23,29,31,37,41,43,47,53,59,61,67,71,73,79,83,89,97], perm=[[0,1,2],[1,2,0],[2,0,1],[0,2,1],[2,1,0],[1,0,2]];
 let cases=0,profiles=[];
 for(let p of ps){const m=x=>(x%p+p)%p, sq=new Set(Array.from({length:p-1},(_,i)=>m((i+1)**2))), chi=x=>!m(x)?0:sq.has(m(x))?1:-1,zc=Array.from({length:p},(_,i)=>i).filter(i=>!m(i*i-i+1)).length;
 let slots=Array.from({length:p-2},(_,i)=>i+2).filter(i=>chi(3*(i*i-i+1))===-1);
 if(slots.length!==(p-zc+chi(3))/2-2*Number(chi(3)===-1))throw Error("slope count");
 let b=p===7?3:slots[0];if(b===undefined)throw Error("no backup");
 for(let a=0;a<p;a++)for(let c=a+1;c<p;c++)for(let d=c+1;d<p;d++){
  // Nine times the negative centered second elementary coefficient; avoid fractions by using a factor 9, a square.
  let r= [2*a-c-d,2*c-a-d,2*d-a-c], negU=m(-(r[0]*r[1]+r[0]*r[2]+r[1]*r[2]));
  let l=chi(negU)===1?b:2,v=[a,c,d];
  if(new Set(perm.map(o=>m(v[o[1]]+l*v[o[2]]))).size!==6)throw Error("miss");
  cases++;
 }
 if([7,11,13,17,19].includes(p))profiles.push([p,b,chi(21),slots.length]);
 }
 return {cases,profiles};
}
console.log(selectCheck());
```
