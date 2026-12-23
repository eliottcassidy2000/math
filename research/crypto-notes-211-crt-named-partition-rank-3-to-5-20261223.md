# Exact three-prime named-factor rank: a 3-to-5 transition

2026-12-23. Follows [crypto-notes 000211 mathematical introduction](https://github.com/anthropics/crypto-notes/blob/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000211-partition-rank-vs-analytic-rank/tex/intro.tex), the source's rank-peeling perspective, the peer [full signature tensor rank](https://github.com/eliottcassidy2000/math/commit/ea1d19ba53cced00f55a532895f4a12dfca27931) and [three-prime marked CRT obstruction](https://github.com/eliottcassidy2000/math/commit/b420e05eff921061ab55c0b9c6a15eb20d6da57b). This strengthens the local rank statement into a complete named-factor budget and gives an exact mixed-prime threshold. Pure finite algebra, not a cryptographic construction or an absolute-shtuka identification.

## Local budget, all signature multisets
Let S=(v_1,...,v_M) be a list of nonzero vectors spanning F_q^d, repeats allowed. Consider T=sum_i (v_i·z)x_i y_i. If the allowed numbers of x-, y-, z-singleton partition summands are r_x,r_y,r_z, define
```
A(k)=max_{U≤F_q^d, dim U<=k} #{i:v_i in U}.
```
There is a decomposition with those upper bounds iff **r_x+r_y>=M-A(r_z)**.

Necessity: annihilate the at most r_z linear z forms, obtaining a subspace W of codimension at most r_z. Over an infinite extension of F_q, choose a generic point of W avoiding the finitely many hyperplanes of signatures not annihilating W (if none, the statement is trivial). At that point, the diagonal bilinear matrix in x,y has rank M−#{i:v_i in W^perp}. Every remaining x- or y-slice is matrix rank at most one. Hence the claimed lower bound, and extending the field cannot alter this necessary rank inequality. Sufficiency: take a maximizing U and a basis for it. All its signature terms are expressible using dim U z-slices. Every other term is simultaneously eligible as an x- or a y-slice, so allocate their M−A(r_z) terms between the two budgets. This proves exactness, not merely a rank inequality.

For the full bank F_q^d minus zero, M=q^d−1 and A(k)=q^min(k,d)−1. The exact criterion is
```
r_x+r_y >= q^d - q^min(r_z,d).
```
In particular the ordinary partition rank is d, since q^d−q^k≥d−k for k≤d. The local matroid structure and the named split label are both relevant; a scalar local partition rank of d does not state the trade-off.

## CRT gluing of three rotated full banks
Over R=Z/30≅F_2×F_3×F_5, use three local copies with full signature banks and designated singleton leg respectively x at 2, y at 3, z at 5. Pad to common vector dimensions (each leg may have length 5^d−1 or larger). This padding preserves necessity by restriction and sufficiency by zero-extension.

The exact global allowable named budgets r=(r_x,r_y,r_z) are the three simultaneous inequalities
```
sum_j r_j - r_i >= p_i^d - p_i^min(r_i,d),
p=(2,3,5).
```
Necessity is reduction at each named prime followed by the local criterion. Sufficiency pads the local decompositions to exactly r_i slots of each label; lift corresponding coefficient arrays individually by CRT. The resulting product terms reduce to the required local terms; hence they equal the prescribed global tensor over R. There is no requirement for the vector spaces or bases at different primes to agree before choosing their CRT lifts.

Consequently the exact global partition rank is
```
d: 1  2  3  4  5  6  ...
rank: 2  4  7  11 15 18 ...
```
and it equals 3d for every d>=5. Proof: the candidate (d,d,d) always works. For d>=5, any r_i<d needs at least (p_i−1)p_i^(d−1)>=2^(d−1)>3d terms on the other two legs; impossible for a total <=3d. Thus all three legs individually need d slots. For d=2,3,4, the p=3,5 legs must each have at least d slots if S<=3d because their deficits exceed 3d (for d=2, p=3 deficit equals 6, the d=2 optimum test below uses S<=4). In d=2, setting r=(0,2,2) works; no S<=3 can satisfy both odd-prime inequalities. In d=3, (1,3,3) works; total 6 forces both 3,5 legs to have 3 slots and the 2 leg none, but 6<7. In d=4, (3,4,4) works; a total <=10 with both odd-prime legs at least 4 leaves r_x<=2 and requires at least 12 other slots. In d=1, total one slot cannot cover both odd-prime requirements; (0,1,1) works. These are exact discrete thresholds, not approximate density or coincidence.

One can also realize a genuine **integer** tensor of that exact *integral* partition rank: lift each term's coefficients to integers and define the tensor to be their actual sum over Z. Reduction yields the prescribed three tensors, so any integral decomposition of fewer slots contradicts the local inequalities. In contrast, rational rank may be lower because denominators can obstruct reduction. The integral tensor is a constructed lift, not an arbitrary preexisting tensor of the same reductions.

## Small exact replay
```js
for(let d=1;d<=10;d++){
 let p=[2,3,5],best=3*d,opts=[];
 for(let x=0;x<=3*d;x++)for(let y=0;y<=3*d-x;y++)for(let z=0;z<=3*d-x-y;z++){
  let r=[x,y,z],s=x+y+z;
  if(s>best)continue;
  if(p.every((q,i)=>s-r[i]>=q**d-q**Math.min(d,r[i]))){
    if(s<best){best=s;opts=[]}opts.push(r)
  }
 }
 console.log({d,best,opts})
}
```
Minimizers at d=3: (0,3,4),(0,4,3),(1,3,3); d=4 uniquely (3,4,4); d>=5 uniquely (d,d,d). This gives the user's 3-to-5 scale a literal setting: local rank remains d, but prime-rotated factor labels cease to share the spare budget by degree five. It does NOT imply that Fermat primes stop at five, or that any of the Platonic/Pollock/Collatz conjectures follows.

## Broader interpretation
The local function A(k) is the maximum multiplicity of a flat in a representable matroid. It is the exact resource dictionary between a z-only decomposition and individual named x/y reads. The CRT layer imposes all simultaneous matroid budget constraints. This resembles the named two-shore comparison algebra and marked saturation: low rank after reduction is insufficient if the required integral summand labels differ from prime to prime. No individual prime may simply choose its own unnamed decomposition and be counted as a globally shared slot.
