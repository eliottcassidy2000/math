# The 2/9 quadratic support bound has exactly one type of equality case

This sharpens [Hadamard's random-matching proof](https://github.com/eliottcassidy2000/math/blob/5c5b9a37d5ac6b8a97d13c0d4b29a20ef01c49a0/research/hadamard-halfweight-fifteen-cubic-gauge-random-matching-proof.md). Let g be a nonzero, real, complement-even polynomial function of degree at most two on the 14-of-28 slice. Then its support fraction is exactly 2/9 if and only if, up to a nonzero scalar, g is the indicator that one named triple is monochromatic. Every other such g has support fraction at least 9/40. The latter is a gap certificate, not a claim that 9/40 is attained.

The witness is literal. On signs x_i∈{−1,1}, the indicator for triple {i,j,k} is (1+x_ix_j+x_ix_k+x_jx_k)/4. Its nonzero fraction is 2·(14·13·12)/(28·27·26)=2/9. Its relevant swaps are just the 75 triple-to-outside pairs.

## Classify the matching event, not just its average

Use Hadamard's random perfect matching M and write Z for the event that g vanishes identically on its transversal cube. A nonvanishing cube contributes support at least 1/4. A relevant matched swap has a nonzero complement-odd affine difference on the other 26 names. If the cube is identically zero, those names must be paired within derivative-coefficient classes. Choosing the smallest class bounds the conditional chance of Z by 1/25, as in the source.

Symmetry under transpositions splits the 28 coordinates into equivalence classes of interchangeable names. For a class of size u≤14 let K be the number of matching edges crossing its cut. Then E[K·1_Z]≤u(28−u)/(27·25). Hadamard's same fourteen thresholds give a strictly better uniform estimate for u≠3: Pr(Z)≤1/10. This is checked by replacing the multiplier 9 in his short integer certificate by 10 for those thirteen rows:

```js
const t=[1,2,1,2,3,2,3,4,3,4,3,4,5,4];
const df=n=>{let s=1n;for(;n>0;n-=2)s*=BigInt(n);return s;};
const fc=n=>{let s=1n;for(;n>0;n--)s*=BigInt(n);return s;};
const C=(n,k)=>fc(n)/fc(k)/fc(n-k);
const D=df(27);
for(let u=1;u<=14;u++){
  let tail=0n;
  for(let j=u%2;j<t[u-1];j+=2)
    tail+=C(u,j)*C(28-u,j)*fc(j)*df(u-j-1)*df(27-u-j);
  const K=BigInt(27*25*t[u-1]), mult=u===3?9n:10n;
  if(mult*(tail*K+D*BigInt(u*(28-u)))>D*K)throw Error(u);
}
```

So a class of any small size other than three immediately gives support at least (1−1/10)/4=9/40. It remains to consider classes that are all triples, except possibly for one large class.

For a triple class B, let A_B be the event of an internal matching edge in B. Then K=3−2·1_{A_B} and E[K·1_Z]≤1/9. Two distinct triple classes B,C are disjoint and Pr(A_B∩A_C)=9/(27·25)=1/75. Adding the two cut bounds and using Pr(Z∩A_B)+Pr(Z∩A_C)≤Pr(Z)+1/75 gives

    4 Pr(Z) ≤ 2/9 + 2/75,
    Pr(Z) ≤ 14/225 < 1/10.

Thus two or more triple classes again yield the gap. If there is no small class, all names are interchangeable and g is a nonzero constant. The only remaining partition is one triple and its 25-name complement. On the fixed-weight slice g then depends only on how many elements of the triple are chosen. Complement-evenness pairs the values at counts 0 and 3, and at counts 1 and 2. The first pair has mass 2/9 and the second has mass 7/9. Equality occurs exactly when the second pair vanishes, proving the classification.

The [half-weight-15 cubic derivative exclusion](https://github.com/eliottcassidy2000/math/blob/a34fd7aa650f0bd0642ffa07e5a15fa819df666b/research/erdos-halfweight-fifteen-no-cubic-gauge.md) is not needed for the equality proof. The split between one and several named small classes parallels the [cube slab's retained pair directions](https://github.com/eliottcassidy2000/math/blob/c9d2dc92be2e39ac1fbd038b67a0c29726d713e6/research/cauchy-cube-octahedral-slab-three-to-five-tournament-tower.md); here the exact statistic is the intersection probability of two matching constraints. The [Petersen hidden coordinate test](https://github.com/eliottcassidy2000/math/blob/d31a7ffde009ab8d22c1f99e822f5c9228f28ef8/research/littlewood-petersen-slab-hidden-coordinate-one-lie.md) is another example where counting marked matching events rather than unmarked sizes changes the answer.
