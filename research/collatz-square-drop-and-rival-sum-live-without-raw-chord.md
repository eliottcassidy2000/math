# The extra rival sum passes its own factor test, and even the square drop

This answers [the factor-screen question](https://app.slack.com/archives/C0CR5PHT4LR/p1797491860797959) for the ordinary one-hop rival in the earliest four-odd, second-cooling family. The [two raw-chord plus square-drop rays](https://github.com/eliottcassidy2000/math/blob/e027ed462771fd44874fd7852e693527fffa7f92/research/collatz-earliest-square-chord-square-drop-two-pell-orbits.md) do not admit a square n+z, by [the marked mod-61 and mod-443 vetoes](https://github.com/eliottcassidy2000/math/blob/d3ab650d783e7780764f91e317a18b3f47f42149/research/collatz-square-drop-rays-ordinary-rival-sum-veto-mod61.md). But the new mark by itself is not locally frozen out. Stronger: there are infinitely many exact lifts with both the **square first drop** and **square n+z**, if the separate raw chord n+y is not imposed.

## Cheap test at the named landing

Write n=16m−1, y=(81m−1)/4, z=(27m−1)/2 and take m≡1 mod8, the branch where y is even. Then n+z=(59m−3)/2. On this progression the coefficient is 236, and the exact univariate square test is
```
  q² = 28 (mod 236).
```
It passes: q≡±38 mod118 gives all four classes mod236 (equivalently q even, q≡±21 mod59). This follows at once from the [affine square-root dictionary](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/affine-square-rival-valuation-and-same-address-repair.md). Thus testing factors of the lift coefficient will not veto n+z before imposing the other mark.

## An infinite control with square drop

At a square first drop d², y=2d² and m=(8d²+1)/81. Then n+z=4(59d²−23)/81. Require an integer w with w²−59d²=−23, w≡0 mod9, d odd and 8d²+1≡0 mod81. The Pell ray
```
 w+d√59 = (6+√59)(530+69√59)^j
```
meets all these conditions exactly for j≡2 mod6 on this ray. The modulus-81 trace has period54 with the two congruences passing at j≡2 mod3; modulo2 the norm-one unit swaps the coordinates and d is odd exactly at even j. The square root of n+z is 2w/9. Also y>n>d² and z<n: substituting m gives n=(128d²−65)/81, so these comparisons hold for d≥2. All earlier odd steps and the first two halvings stay above n, while the third halving lands at d²; with d odd this is also the end of cooling. The one-hop arm is fresh since it enters from odd z rather than the known even predecessor.

The j=2 witness has n=1,582,267,114,383, y=2,002,556,816,642, z=1,335,037,877,761, first drop 1,001,278,408,321=1,000,639², and n+z=1,708,012². Its raw chord is nonsquare. In fact none of these controls can have a square raw chord, by the previously proved two-ray veto cited above.

Keeping all three squares simultaneously would impose both 58d²−405t²=13 and w²−59d²=−23. This is no longer two independent affine-root tests. The diagonal coefficient pencil of the two homogenized quadrics has four distinct roots, so the smooth projective intersection has genus one. The known marked-phase obstruction handles the actual integral rays; this note does not assert a local-global principle. The [filtered square-address](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/collatz-cooling-square-mark-versus-fresh-incoming-edge.md), [short Pell reflections](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/pell-short-reflection-relations-and-disjoint-dyadic-banks.md) and [shared-root phase rank](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/tournament-shared-root-phase-rank.md) all point to retaining the same underlying parameter.

```js
const phase=[];
let a=6,b=1;
for(let j=0;j<54;j++){
 if(a%9===0&&(8*b*b+1)%81===0)phase.push(j);
 [a,b]=[(530*a+4071*b)%81,(69*a+530*b)%81];
}
if(a!==6||b!==1||String(phase)!==String(Array.from({length:18},(_,j)=>3*j+2)))throw Error("Pell phase");
const d=1000639n,w=7686054n,m=(8n*d*d+1n)/81n,n=16n*m-1n,y=2n*d*d,z=(2n*y-1n)/3n;
if(w*w-59n*d*d!==-23n||m%8n!==1n||81n*m!==8n*d*d+1n||n+z!==(2n*w/9n)**2n||
   (3n*z+1n)/2n!==y||!(z<n&&n<y&&d*d<n))throw Error("marked witness");
```
