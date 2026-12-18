# Subset avoidance and unit-switch coverage on Petersen's critical group

Two separate source methods suggest keeping more than an index. [Zhuang–Li–Cai–Yang, Theorem 1.6](https://arxiv.org/html/2612.28414v1#S1.SS2) computes a subset-avoidance capacity using the subgroup structure and the marked target. [Matsukawa–Nakano, §§1 and 3–4](https://hexagonmath.org/pdf/2612.03275v1) claim the Lichtenbaum special-value formula with its regulator lattice and its 2-primary factor; their comparison tracks local-condition determinants and residue-image indices at a specified p-adic precision. We reviewed these mechanisms, not the full Lichtenbaum proof. The finite theorem below uses the first source and the [archived Petersen switch carry test](https://github.com/eliottcassidy2000/math/blob/250ff38d420b72c36d1fa15190e5776f8dde8698/research/petersen-double-triple-switch-sharp-integer-energy-excess.md), not the Lichtenbaum claim. It illustrates why an integer index and the marked classes inside it are different data.

## One closed-form consequence for targets in the finite group

The [critical-group calculation](https://github.com/eliottcassidy2000/math/blob/38e22e3b4653b5ac4510788caea86510f8537e9d/research/weil-petersen-switch-all-charge-classes-and-continuous-radius.md) gives G=C₃₉×C₃₅₁ and |G|=13,689. The group theorem in the subset-avoidance paper is about closed additive submonoids of [0,∞)×G avoiding (1,ν), measuring mean area up to cutoff d. At d=1/3, its exact capacity is
```
  1/9   if ν is not in 3G  (12,168 classes),
  1/12  if ν is in 3G      ( 1,521 classes).
```
Indeed the paper gives S(1/3)=1/12. The only prime staircases that can appear for this group are P₃ and P₁₃, which at this cutoff are 1/9 and 5/78 respectively by the staircase formula. A subgroup of index three misses ν exactly when a linear functional on G/3G detects ν; if ν lies in 3G, any subgroup detecting it has index at least nine, and its capacity term is at most 1/27. The two group factors contribute one mod-three coordinate each. Thus even on one fixed determinant, changing the marked target changes the exact avoidance capacity. This statement has the hypotheses of Theorem 1.6 and is not about a finite bank of physical switch uses.

## A separate exact finite result for the physical marks

For charges (x,y,z) on the three actual switches, the group element is
```
  (x−y mod 39, z−y−37x mod 351).
```
Give a bank A, B, C copies of the three respective positive unit switches. Choose any subset; equivalently 0≤x≤A, 0≤y≤B, 0≤z≤C. The minimum size of a bank meeting *all* residue classes is exactly **84**. The optimal ordered count triples are all permutations of **(10,37,37), (19,28,37), (28,28,28)**, ten ordered banks in all. The three switch names are retained and a repeated copy is a selectable event, not the same act of selecting one event twice.

For a fixed pair (A,B), in each of the 39 first-coordinate rows list the second-coordinate values at z=0. Their union of forward cyclic intervals of length C+1 (after allowing z) fills the row iff its largest cyclic gap is at most C+1. Empty rows never fill. Thus there is an exact one-dimensional gap test for each row, with no integer programming or spectral tolerance. The finite search only has to consider A+B≤84, because the certificate below attains 84. It also rules out every smaller budget. For comparison if one changes the marked unit generators of the *same* abstract group to the two factor generators and repeats the second as a third mark, the minimum unit-bank budget is 38+350=388 by independent residue coverage. Neither group order nor the prime-primary orders alone determine this marked finite problem.

This is the unweighted unit-switch model; arbitrary weighted subsets, a continuous phase window, and arithmetic local conditions are different problems. The row test is analogous to the [cyclic reset capacity calculation](https://github.com/eliottcassidy2000/math/blob/ad313009ea922144b1802861707dc13112310212/research/weil-gilbreath-widest-gap-exact-one-return-rounding.md) but does not make an estimate for actual prime gaps. In the [marked split-prime bank](https://github.com/eliottcassidy2000/abstract-structures/blob/60122467f8ab81c5bf0514157c01e9de1d52b0ac/abstract-concepts/split-prime-valuation-width-of-subset-rotation-banks.md), too, a count of allowable choices does not retain where those choices land. These finite comparisons are not new instances of the claimed Lichtenbaum formula and do not construct an absolute shtuka.

```js
const mod=(x,p)=>(x%p+p)%p;
let best=84,winners=[];
for(let A=0;A<=84;A++)for(let B=0;A+B<=84;B++){
 const rows=Array.from({length:39},()=>new Uint8Array(351));
 for(let x=0;x<=A;x++)for(let y=0;y<=B;y++)
  rows[mod(x-y,39)][mod(-y-37*x,351)]=1;
 let C=0;
 for(const row of rows){
  const first=row.indexOf(1);if(first<0){C=999;break}
  let prev=first;
  for(let z=first+1;z<351;z++)if(row[z]){C=Math.max(C,z-prev-1);prev=z;}
  C=Math.max(C,first+351-prev-1);
 }
 if(A+B+C<best){best=A+B+C;winners=[];}
 if(A+B+C===best)winners.push([A,B,C]);
}
if(best!==84||winners.length!==10||winners.some(a=>
 !["10,37,37","19,28,37","28,28,28"].includes(a.slice().sort((x,y)=>x-y).join())))
 throw Error([best,winners]);
```
