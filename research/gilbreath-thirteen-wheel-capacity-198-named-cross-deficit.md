# Thirteen-wheel crown capacity is between 166 and 198

This improves the [200 upper bound](https://github.com/eliottcassidy2000/math/blob/db4ac013b36d616446d5b608da89b3969e9d4226/research/gilbreath-thirteen-wheel-capacity-200-upper.md) in the two-witness disjoint-tile compiler. The lower bound of 166 is unchanged. This is not a prime-wall theorem.

**Set-up.** Split the row family into x supports of weight ≤6, the low family L, and y complements of original supports of weight ≥7, the family R. Every member of L meets every member of R at least twice: this is exactly one of the original directed differences. Within each family the two directed differences are at least two. If the whole family has more than one row, all its oriented supports have weights 2 through 6.

For each 4-set Q, let d_Q count the size-six R rows containing Q, and let D_Q=4−d_Q. The outside pairs of those rows are disjoint, so d_Q≤4. If R has z smaller rows, then Σ D_Q=2860−15(y−z). Define its opposite-side hit mark
M_Q=Σ over A in L disjoint from Q of 35/binom(13−|A|,4).
Then Σ M_Q=35x and Σ M_Q²≤35x+5x(x−1). For the square bound, each row contributes at most 35 in its own square because its per-hit weight is at most 1. For distinct rows A,B of sizes w,w', the footprint intersection has size at most binom(11−max(w,w'),4), by two directed differences. After multiplying their weights its contribution is at most 5; the replay below checks the 25 size pairs.

**Use the same Q for both marks.** Every A disjoint from Q must contain both elements of each of the d_Q outside pairs: those are its only opportunities to meet a six-row through Q at least twice. If D_Q=0, the eight required points force M_Q=0. If D_Q=1, the common six-point core allows only one such A, so M_Q≤1. If D_Q=2, the common four-point core leaves at most two elements per A on five remaining points; two directed differences make those remainders disjoint pairs if there is more than one. Thus M_Q≤2. Set g(M)=1.08M−0.1M². It is at most 0.98 on [0,1], at most 1.76 on [0,2], and has global maximum 2.916. Consequently D_Q≥g(M_Q).

Now lift the immediate shadows of the z smaller R rows to all containing 4-sets. The previous chain count gives at least 5z distinct such Q. On every one, d_Q=0 (otherwise an R six-row would leave at most one point of the smaller row outside). Also M_Q=0 because any low A meets the corresponding smaller R row at least twice, and at least one point of intersection survives deletion of one element. These named defects can therefore be charged a full 4 *in addition* to the g contribution. Summing proves
`2860−15y ≥ 34.8x−0.5x²+5z`.
The swapped bound is also valid, with the number of smaller L rows as the last term. Dropping these nonnegative last terms already eliminates 199. Earlier charging arguments could not add the full defect because they had not fixed both marks on the same Q.

**Replay.** Use the [201-upper profile verifier](https://github.com/eliottcassidy2000/math/blob/59b44f39f9f1977bda13f265346e314a47549aea/research/gilbreath-thirteen-wheel-two-witness-capacity-201-upper.md) without changing its functions; replace its final driver below. The x,y≤185 restriction is the general triple-deficit argument of the [200-upper note](https://github.com/eliottcassidy2000/math/blob/db4ac013b36d616446d5b608da89b3969e9d4226/research/gilbreath-thirteen-wheel-capacity-200-upper.md), not a uniform-weight assumption.
```js
for(let w=2;w<=6;w++)for(let v=2;v<=6;v++)
 if(1225*C(11-Math.max(w,v),4)>5*C(13-w,4)*C(13-v,4))
  throw Error('moment');
for(const [n,want,remain] of [[200,13,0],[199,18,0],[198,41,18]]){
 const F=frontier(n).filter(([x,y])=>x<=185&&y<=185);
 const R=F.filter(([x,y])=>10*(2860-15*y)>=348*x-5*x*x
                        &&10*(2860-15*x)>=348*y-5*y*y);
 if(F.length!==want||R.length!==remain)throw Error([n,F.length,R.length]);
}
```
A family larger than 198 has a 199-row subfamily, so the finite check at 199 alone suffices. The surviving 198 profiles are mainly substantially more balanced; don't imply any are realizable. Both the lower 166 code and the exact prime-budget range 133–166 are unchanged.

