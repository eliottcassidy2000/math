# Minimum physical gap loses infinitely often under square Mondrian stretches

[Shannon's square-axis theorem](https://github.com/eliottcassidy2000/math/blob/3b78489f082d9285ee3c6c3faf4eb0f52d64a096/research/mondrian-square-axis-scales-sharp-768-pell-gap.md) gives minimum physical gap 768. Unlike the [ordinary Bézout frontier](https://github.com/eliottcassidy2000/math/blob/92504db79c8f34a3d2c1ec6d0735fb5fc1de6a95/research/mondrian-24-exact-near-square-budget-frontier.md), the square-scale budget frontier does not eventually use only the minimum gap. The gap-8328 packet furnishes infinitely many whole budget intervals where every affordable gap-768 drawing loses.

Set d=672x²−275y², K=184800, α=√672 x+√275 y. The axis scales are x²,y², the scale-product budget is (xy)² and the physical gap is 24|d|. For positive x,y,
```
xy = (α²−d²/α²)/(4√K),
min(672x²,275y²) = (α²−2|d|+d²/α²)/4.
```
In particular the relative distortion |d|/min(672x²,275y²) is strictly decreasing in the single score α/√|d|>1, even across different norms. Budget order is not score order.

## Two minimum-gap packets, one interruption

Use the integral norm-preserving Pell transformation of the linked theorem, which multiplies α by ε=202119548401+470172621√K. All norm −32 solutions with y>0, integral x, lie in the two ε-orbits represented by (−87,136) and (+87,136). Indeed reduce α to [√(32/ε),√(32ε)); both α and 32/α are then at most √(32ε), so y=(α+32/α)/(2√275)<220000. The finite check below gives only (|x|,y)=(87,136) in this larger range. Their respective α values A_− and A_+ are in the reduction interval since A_−A_+=32 and 4500<A_+<4520. The source rules out the positive sign at |d|=32 and proves all positive norm −32 pairs are strict.

Now (7,11) has norm −347 and C=7√672+11√275 satisfies 360<C<370. Every forward iterate stays coprime and strict. To verify strictness, for each forbidden affine scale ratio a/b reduced, check the integer D=672a−275b. A collision at norm −347 requires D<0 and D dividing −347, and none do (replay below).

For each k≥1, inspect the budget at α=Cε^k. The last affordable gap-768 drawing has α=A_−ε^k; the next has α=A_+ε^k. Indeed all these pairs are positive, and after scaling 4√K·xy by ε^(−2k), the three quantities are A_−², C², A_+² minus their respective corrections d²/(α_base² ε^(4k)), smaller than A_−² in the first case and smaller than 1 in the other cases. Across consecutive periods the two minimum orbits interleave since A_+<A_−ε. Yet C/√347>19 and A_−/√32<0.002. The score comparison proves that the gap-8328 drawing beats every affordable gap-768 drawing from its budget until the next A_+ budget. No claim is made that the norm −347 drawing itself is optimal there.

## Finite reduction of the eventual frontier

For any large budget B put w=(16KB)^(1/4). In the A_+ orbit choose the last α≤w; then w/ε<α≤w. This drawing is affordable and has scaled shorter side at least α²/8, giving an error at most 256ε²/w². Any competitor has scaled shorter side ≤√(KB)=w²/4, so it must have |d|≤64ε² to tie or win. This coarse but effective cap is independent of B. For each allowed d≠0 reduce α to [1,ε); the conjugate d/α is bounded there too, hence bounded x,y give a finite box of orbit representatives. Each forbidden affine ratio meets a fixed nonzero determinant line in at most one pair. Thus the finite collection of Pell progressions, taking the largest affordable legal iterate from each, computes the eventual exact frontier. At least one nonminimum norm progression is needed.

Three archive proofs of distinct steps: the additive Bézout budget above; the [Collatz mod-19 Pell return](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/guarded-computation/collatz-square-join-pell-mod19-three-realized-cells.md) for the marked integral orbit; and [selected Paley windings](https://github.com/eliottcassidy2000/math/blob/1927d6b7aba3d6a5c886eb3219130659a818eeda/research/paley-seven-selected-winding-all-integral-directions-and-large-moduli.md) for replacing an infinite parameter set by a finite marked bank. These transfer methods, not conjecture resolutions.

```js
const sol=[];
for(let y=1;y<=220000;y++){
 const n=275*y*y-32,x=Math.round(Math.sqrt(n/672));
 if(672*x*x===n)sol.push([x,y]);
}
if(JSON.stringify(sol)!=="[[87,136]]")throw Error("reduced norm census");
const w=[768,1280,14080,1408,12672,1584,11088,1848,7700,1540,5775,1925,
4200,1575,1920,6720,1680,3465,2688,1792,2240,5040,5376,8960];
function gcd(a,b){while(b)[a,b]=[b,a%b];return a;}
for(let i=0;i<w.length;i++)for(let j=i;j<w.length;j++){
 const D=w[i]*w[j],g=gcd(4435200,D),z=672*(4435200/g)-275*(D/g);
 if(z<0&&-347%z===0)throw Error("collision");
}
if(672*7**2-275*11**2!==-347)throw Error("norm");
```
