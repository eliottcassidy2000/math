# Period budgets for additive inverse towers form a min-plus envelope

December 12, 2026. In a binary additive inverse tower, all intermediate period-divisibility budgets reduce to one height bound per optional factor at the endpoint. The surviving histories form an affine subspace of the terminal inverse fiber, and the base-two log fraction lost has an exact formula. For the period-three example of [Riemann's activation-time law](https://github.com/eliottcassidy2000/math/blob/35cc9a3af64fd15b2bfeba784cc7f94a6cda5a9c/05-knowledge/results/riemann_additive_ca_exact_inverse_tower_activation_and_minimal_periods_20261212.md), the reported factor of two at depth four is the start of an unbounded exponential loss: **at every power-of-two horizon H≥4 the fraction is exactly 2^(3−H)**.

## Exact endpoint reduction

Work in a coherent periodic Frobenius chart over F₂. Write q for a monic irreducible shift factor and b=v_q(P) for its valuation in the additive rule. An endpoint at horizon H determines all previous words by forward iteration. If the q-height of the endpoint is R, the height of the depth-j word in its history is
```text
max(0, R−(H−j)b).
```
Indeed, multiplication by q lowers a positive height by one, and multiplication by a local unit preserves height. If a period budget at depth j is N_j (meaning the period must divide N_j), set c_j=v_q(T^N_j−1). This is zero when the odd root order of q does not divide N_j, and otherwise 2^v₂(N_j). Enforcing all budgets is therefore equivalent to
```text
R ≤ min over 0≤j≤H of [c_j + (H−j)b].
```
This equivalence includes the exact boundary and is a single endpoint test, not successive independent sampling.

If the target's q-height r is positive, every depth-H inverse has height r+Hb, contributing 2^(Hb deg q) choices if the budgets pass, and zero otherwise. If the target component is zero, inverses fill the height-Hb kernel. The terminal-height caps for the two tests are
```text
B_end = min(Hb,c_H)
B_all = min[Hb, min_j (c_j+(H−j)b)].
```
The q-factor contributes 2^(B_all deg q) choices to the all-depth count. The exact fraction of terminal-feasible histories that satisfy all budgets, provided the forced components pass, is
```text
2^(−sum over optional q of deg(q)*(B_end−B_all)).
```
CRT gives independence, and the surviving locus is a product of affine fibers for the forced factors and smaller vector subspaces for optional factors. For simultaneous **least** periods use their divisibility budgets: every possible period at each depth is already a multiple of the least one. The online envelope obeys B_all(H+1)=min(c_(H+1), B_all(H)+b), initialized at zero for an optional factor.

This also applies to a finite rectangle of commuting rules with a prescribed common top. Replace (H−j)b by the sum of (H_i−j_i)v_q(P_i) over the coordinates. Every interior word is a projection of the top, so the same minimum over monitored subaddresses is necessary and sufficient. It counts common tops, not independently prescribed legs; the distinction is exactly what [the fixed-width gluing fraction](https://github.com/eliottcassidy2000/math/blob/419e85233ab0192d8045d9c5da86d24db3dfc55c/05-knowledge/results/heraclitus_additive_inverse_cube_naive_gluing_fraction_20261212.md) illustrates.

## A dyadic phase diagram for the entropy loss

For the least-period budgets the forced odd part is constant. A factor whose odd order does not divide it never enters either count. For a permitted optional factor, the budget is the least power of two at least the largest active height. The latter is eventually r+v j, where v is the largest active valuation and r is the largest initial height among factors with that valuation. If v=0 the cap is constant and there is no loss. If b≤v, Hb and every earlier jb fit their budgets, so there is again no loss.

Suppose b>v>0 and put α=b/v. On a late plateau where c_H=2^n write x=vH/2^n. Then, uniformly through the plateau,
```text
B_end / 2^n = min(αx, 1)
B_all / 2^n = min(1, 1/2 + α(x−1/2)) + O(2^(−n)).
```
For the proof, within any constant cap plateau the candidate c_j+(H−j)b is smallest at its rightmost j. On completed plateau 2^i, that right endpoint is floor((2^i−r)/v) for all sufficiently large i. Its candidate is bH+(1−α)2^i+O(1), so the most recent completed plateau wins for large n, since 1−α<0. The finite earlier candidates and Hb are eventually larger than that most recent candidate. The only remaining competitor is c_H at the endpoint itself. This yields the formula.

The maximal leading loss in units of 2^n is min(α−1,1)/2, attained just after a dyadic jump. It vanishes again near the end of each plateau. For P=(T+1)^3(T²+T+1)^2 and target 110 repeated, the optional factor is T+1 with b=3 and the active height is 1+2j. For a power of two H≥4, its terminal cap is B_end=3H. The last completed plateau has cap 2H and ends at H−1, so B_all=2H+3. For the earlier completed plateau of cap 2^i the candidate is 3H−2^(i−1)+3 (i≥1), no smaller; the initial cap-one candidate is 3H+1. The exact loss is therefore H−3 bits. At H=4 this recovers the factor of two, at H=8 it leaves 1/32, and at H=16 it leaves 1/8192.

This is a finite additive calculation, not a count for nonlinear Rule 30 or an arithmetic descent theorem.

## Replay

Node.js: 217,620 direct height comparisons and 13 exact dyadic-horizon checks.
```js

const cap = n => 2**Math.ceil(Math.log2(n));
const lim=(H,p,c)=>Math.min(H*p,...c.map((b,h)=>b+(H-h)*p));
let checks=0;
for(let H=0;H<=12;H++)for(let p=1;p<=9;p++)for(let v=0;v<=9;v++)for(let r=1;r<=6;r++){
 const c=Array.from({length:H+1},(_,h)=>cap(r+v*h));
 const sim=lim(H,p,c);
 for(let R=0;R<=H*p;R++){
  if((R<=sim)!==c.every((b,h)=>Math.max(0,R-(H-h)*p)<=b))throw Error("bound");
  checks++;
 }
 if(p<=v&&sim!==H*p)throw Error("slow");
}
let plateau=0;
for(let n=2;n<=14;n++){
 const H=2**n, c=Array.from({length:H+1},(_,h)=>cap(1+2*h));
 if(Math.min(3*H,c[H])-lim(H,3,c)!==H-3)throw Error("example");
 plateau++;
}
console.log(checks,plateau);
```
