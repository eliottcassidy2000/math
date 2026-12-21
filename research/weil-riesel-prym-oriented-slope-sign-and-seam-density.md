# The fixed-base Prym sees an orientation invisible to polarization degree

Assume End(E)=Z. In the [triangular A₂ model](https://github.com/eliottcassidy2000/math/blob/9c021c43e88ef7d7a7a15d5a375339ad85e2ea40/research/hadamard-riesel-prym-A2-polarization-and-three-torsion-gluing.md), an elliptic subgroup is a primitive line of slope (a,b), but an **embedding with a named source E** retains (a,b) and (−a,−b) separately. Write H for the [six polarized symmetries fixing the glued base pointwise](https://github.com/eliottcassidy2000/math/blob/4867b1bb68264262c87e64ca9441e29175bdf036/research/weil-riesel-prym-polarized-symmetry-and-fixed-base-gluing.md). For embeddings, the invariant that distinguishes H from the full polarized group is the sign of the cubic
```
C(a,b)=a b(a−b).
```

## Oriented slope read

The two generators of H send (a,b) to (−b,a−b) and (b−a,b). Both preserve C exactly. The full polarized group is H union (−I)H, and −I negates C. Thus, as soon as C≠0, each full polarized orbit splits into exactly two H-orbits, separated by the sign of C. When C=0, primitivity forces one of the six shortest roots; H acts transitively there (one of the negative reflections sends (1,0) to (−1,0), and rotation cycles the three lines). This is a complete rule: use the [three unordered projection degrees](https://github.com/eliottcassidy2000/math/blob/7fd2c4a13fe8095ee4da4310202035074d906496/research/euler-riesel-triangular-degree-first-collision.md) to determine the full orbit, then the cubic sign for its fixed-base refinement.

The first such split is at **degree 6**, namely (2,1) versus (−2,−1). Both have the same three projection degrees {4,1,1}, but their signs differ. This is not the degree-14 distinction between cyclic orbits of **unoriented** slopes in the [all-degree direction census](https://github.com/eliottcassidy2000/math/blob/f2ebb2fc7c9deba3c10446660e602e6b5f52da02/research/hardy-riesel-non-cm-prym-all-elliptic-degree-spectrum.md): forgetting the source mark identifies opposite embeddings and makes H act on lines just like the full group. At degree 6 the orientation can also be detected by the actual map from the named E[3] to the glued antidiagonal, which the two signs invert.

## The binary 3-torsion seam is redundant, and it appears one quarter of the time

Set N=a²−ab+b², so the polarization degree is 2N. For a primitive pair, the intersection with the antidiagonal E[3] is either zero or all of that subgroup's 3-torsion. The latter occurs exactly when a+b≡0 mod 3. Since N≡(a+b)² mod 3, the yes/no seam read is **already determined by the degree for every slope**, not just at the first collision 182. This does not make the *actual map* on torsion redundant.

For N≤X, the number of full polarized slope orbits is
```
 X/(π√3) + O(√X log X).
```
Indeed, the ellipse N≤X has area 2πX/√3, primitive lattice points have density 1/ζ(2) by Möbius inversion, and the generic full orbit of a primitive vector has size 12. The error follows by summing lattice-point boundary errors O(√X/d+1) for multiples d≤O(√X). The boundary orbits contribute O(1), as their vectors are primitive on fixed rational lines. For each nonzero pair mod 3 the same inversion omits d divisible by 3 and gives one eighth of the total leading coefficient: the sublattice has index 9 and the omitted Euler factor is (1−1/9). Exactly two of the eight classes have a+b=0, so seam-bearing full orbits number
```
 X/(4π√3) + O(√X log X).
```
The same limiting fraction holds for oriented H-orbits, since all but the shortest orbit split uniformly. These are full orbit counts through a degree cutoff, not counts of distinct degree values.

## Cross-checks from the archive

The [marked shear torus](https://github.com/eliottcassidy2000/math/blob/13e8100f3896a42dd6a84d19e42f075fcb43625b/research/littlewood-riesel-grid-torus-marked-shear-and-sixth-walk.md) is another instance of a slope that carries a mark beyond the abstract deck group. The [Paley torus split quartets](https://github.com/eliottcassidy2000/math/commit/f0c9f7376277260c005ae3917eb062c5eea3ff41) retain a sign after permutation-invariant geometric summaries; here the cubic flips under exactly the larger group's missing coset. The [weighted Pell phase bank](https://github.com/eliottcassidy2000/math/blob/ef4ada70bb6818dc2c8f42f860f086da0d01ebbd/research/weil-erdos367-pell-phase-bank-all-deficit-ratios.md) illustrates a different case in which the compressed aggregate preserves a quantitative bound, but here the degree aggregate provably cannot preserve orientation.

```js
const C=(a,b)=>a*b*(a-b);
const N=(a,b)=>a*a-a*b+b*b;
for(let a=-80;a<=80;a++)for(let b=-80;b<=80;b++){
 if(C(-b,a-b)!==C(a,b)||C(b-a,b)!==C(a,b)||C(-a,-b)!==-C(a,b))throw Error("cubic");
 if((N(a,b)%3===0)!==((a+b)%3===0))throw Error("seam");
}
```
