# The six-port clock can absorb an omitted state at leakage 1/4

At Nv=3π and with the six singleton reads exactly zero, every clock state is a three-subset of six marked ports. Earlier, [holding every pair at its own optimum](https://github.com/eliottcassidy2000/math/blob/6312b8f01b82bba22b6d6804858ad7fb47de4d03/research/six-port-minimum-pair-clock-projective-plane-triple-obstruction.md) forced a missing state to cost 2/5 on a named triple. If the pairs may be reoptimized together with the triples, the exact worst proper-cut leakage with at least one missing state is **1/4**, attained first at **16 states**. With all twenty states it is 1/5. With at most fifteen states it is strictly larger than 1/4; the precise values there are not identified.

## Lower bound from the omitted triple

Call the absent state C and write p_k=P(|B∩C|=k), where B is the state. Then p₃=0. Exact singleton balance gives E|B∩C|=3/2; writing t=p₀ therefore gives p₁=1/2−2t and p₂=1/2+t. The triple read of C is 4t. The mean of its three internal pair reads is 4p₂/3−1=−1/3+4t/3. Thus the worst leakage is at least

    max(4t, 1/3−4t/3) ≥ 1/4,

with equality only at t=1/16. The same internal pair mean holds on Cᶜ by the singleton balances. If the worst leakage is 1/4, each of the six internal pairs is exactly −1/4, since their means already attain that bound.

## Named lower bound on state count

Arrange the 18 middle states in two complementary 3×3 arrays. Y_ij is the probability of the state consisting of C minus port i, plus port j from Cᶜ. X_ij is its complementary state. Read both arrays in units 1/16. All row and column sums of Y are 3, those of X are 2: an internal pair of C selects a row of Y, and an internal pair of Cᶜ selects a column of X plus the state Cᶜ of weight 1/16. The other sums then follow from singleton balance. A cross pair at i,j has read 1/4−(X_ij+Y_ij)/4 in these units. The named triple on that same complementary group has magnitude |X_ij−Y_ij|/4. Hence the allowed cell bounds are

    X,Y ≥ 0,  X+Y ≤ 2,  |X−Y| ≤ 1.

In one cell, either entry is at most 3/2, and an entry with its partner zero is at most 1. Every row needs at least two positive X entries and two positive Y entries. If it used only four positive entries total, both supports would have size two. To sum Y to 3, both its entries would then have to be 3/2, each with a positive X partner, and the cell bounds would force both partners to be exactly 1/2. This contradicts the X row sum of 2. Thus at least five entries per row are nonzero. Including Cᶜ, the support needs at least sixteen states. Compactness on the finitely many smaller support faces makes the inequality strict below sixteen.

Equality construction: X has diagonal 1 and off-diagonal 1/2; Y has diagonal 0 and off-diagonal 3/2. Put mass 1/16 on Cᶜ and none on C. The row and column sums and cell inequalities verify all pair, triple, and singleton tests; complementary cuts account for the remaining orders. This uses sixteen states, not the nineteen of the law invariant under separate permutations inside C and Cᶜ.

## Structural scope

The [Petersen dual](https://github.com/eliottcassidy2000/abstract-structures/blob/9ac0099e058607de5a394af4c4f3296c70992539/abstract-concepts/six-port-petersen-dual-named-triple-clock.md) belongs to the ten-state pair-optimal endpoint. The present 3×3 matrices belong to the reoptimized endpoint: the overlap records whether the same named port pair survived on both shores, and the sum and difference are separate reads. Like [marked binary matrix halves](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/marked-binary-matrix-halves/README.md), the individual budgets do not determine the joined cut. These are finite exact clocks, not arithmetic divisor-location estimates.

```js
const C=7, FULL=63, pc=x=>x.toString(2).replace(/0/g,'').length;
const W=new Map([[FULL^C,2]]);
for(let i=0;i<3;i++)for(let j=0;j<3;j++){
 const c=(C^(1<<i))|(1<<(3+j));
 if(i!==j)W.set(c,3);
 W.set(FULL^c,i===j?2:1);
}
if(W.size!==16||[...W.values()].reduce((a,b)=>a+b)!==32)throw Error('state count');
const E=A=>[...W].reduce((s,[B,w])=>s+w*(pc(A&B)%2?-1:1),0);
for(let A=1;A<FULL;A++){
 if(pc(A)===1&&E(A)!==0)throw Error('singletons');
 if(Math.abs(E(A))>8)throw Error('cut');
}
if(E(C)!==8)throw Error('not sharp');
```
