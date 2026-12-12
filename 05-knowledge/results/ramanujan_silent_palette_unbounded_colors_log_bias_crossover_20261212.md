# Growing palettes shift the silent two-edit crossover by a logarithm

Extend [Cauchy's compact-bias crossover](cauchy_silent_palette_compact_bias_neutral_crossover_20261212.md) to **arbitrarily many nonneutral colors**, with no lower bound on individual masses. The palette may depend on n or be countably infinite; reversal pairs the nonneutral colors with equal mass. There is one fixed neutral color of mass eta. Colors on unordered pairs are independent, with reversal used when the orientation is changed.

Write v_i for the conditional nonneutral weights, q_j=sum v_i^j, and put

    tau=(eta/n)(q_2/q_3)^(n-3),   kappa=(n-3) log(q_3/q_2^2).

Assume tau is bounded. Uniformly over these palettes, the three conditional odds given the existence of a two-edit silent move are obtained by normalizing

    [(1-q_2)/(q_2-q_3)] tau  :  1  :  exp(-kappa)/[4(q_2-q_3)].

The entries are a neutral swap, a triangle, and a double swap. The error in the normalized probabilities tends to zero uniformly. This concerns exactly two edits; [Lagrange's growing edit budget](lagrange_silent_palette_even_edits_neutral_crossover_growing_budget_20261212.md) is a separate limit.

## The new scale

For a uniform palette with p growing to infinity, the triangle vanishes even at perfect color balance. The odds tend to the normalization of (4 tau,0,1), in the sense of a vanishing difference if tau varies. Keeping triangles and double swaps together instead requires kappa=log(1/q_2)+O(1) when q_2 tends to zero, because q_2-q_3 is comparable to q_2. This logarithm is invisible if p is held fixed.

For an explicit three-way family, let p be a multiple of four tending to infinity with log p=o(n). Give half the colors weight (1+h)/p and half (1-h)/p, each half closed under reversal. Then

    q_2=(1+h^2)/p,  q_3=(1+3h^2)/p^2.

For any desired d,t>0 choose h with kappa=log(p/(4d)) using the small root in h^2 of the displayed power-sum ratio. Existence follows because log(1+3u)-2log(1+u) increases from zero on 0<=u<=1/3, has derivative one at zero, and log(p/(4d))=o(n). Thus h^2 is asymptotic to log(p)/n. Choose tau=t(q_2-q_3)/(1-q_2). The conditional odds tend to (t,1,d). In particular three equal carriers survive at a relative bias of order sqrt(log p/n), not the fixed-palette 1/sqrt(n) scale.

## Why the counting error is still uniform

The exact marked expectations U,T,D for the three carriers are those in [Lagrange's two-edit orbit calculation](lagrange_silent_palette_three_carrier_rare_neutral_crossover_20261212.md). Let S_j be the unconditional power sums, and S=S_2. Every nonneutral weight is at most 1/2 by reversal pairing. Also max v_i<=sqrt(q_2), q_3/q_2<=max v_i, and q_j>=q_2^(j-1) by Jensen for the size-biased color. Thus

    eta <= O(n) q_2^((n-3)/2),   max unconditional weight <= 1/2

for large n. In particular S<=1/2. We have S_j/q_j=1+O(eta+eta^j/q_j) for j=2,3. The displayed estimates bound every resulting exponentiation error by o(1) uniformly, even if q_2 is arbitrarily small. Moreover q_2-q_3>=q_2/2. The omitted double-swap term (two neutral closing arcs and one defective two-orbit) has ratio (2n-6) eta^2(1-S)/[(1-eta)^2 S] to D, again uniformly o(1). This proves the rate ratios for the three marked masses without using compactness.

It remains to bound spurious carriers and overlaps against T, which is at least a constant times n^4 S^(2n-5) for large n. Indeed S_3>=S^2 and S-S_3>=S/2.

* **Bounded supports.** Delete the support vertices and a bounded number of exceptional outside vertices. At each remaining vertex, a joined equality partition of rank at least three (rank is the number of independent equality links) costs at most max(S_4,S_3 S,S^3), at most S_3 sqrt(S). Here S_4<=S_3 max w_i<=S_3 sqrt(S); the other two are bounded by S_3 S. Any carrier other than the three named types imposes rank at least three, as do two distinct non-single-swap carriers. These are just the cycle partitions: one triple, or two pairs, cannot remain the same after adding a distinct rank-two partition. A pair of carriers involving a single swap instead costs at most S_3 per ordinary outside vertex (rank at least two) and has an independent factor eta on its internal neutral arc. Two distinct single swaps also impose rank at least two and require distinct neutral internal arcs. Polynomial counts of labels and exceptions, and any fixed inverse powers of S_3, are absorbed by sqrt(S) raised to n-O(1) or by eta. For the second bound one can replace q_2 by S in the eta bound at a bounded multiplicative loss, since S>= (1-eta)^2 q_2 and n eta=o(1).
* **Large support.** For s moved vertices the permutation has at least s(n-2)/2 unordered edges in nontrivial orbits. This follows by subtracting the fixed-fixed edges and at most s/2 internal transposition edges. After omitting the edited links, the rest contains a forest with at least s(n-2)/4-2 equality links (drop one link per intact cycle; each orbit has length at least two). A component with j>=2 edge-variables has probability S_j<=S^(j/2), by monotonicity of the l^p norm, and reversal preserves the weights. The union over the forest is therefore at most S^(s(n-2)/8-1), since the number of variables is at least its number of links. This is the important replacement for a bound by a constant maximal weight: the estimate gets stronger as the palette spreads out. Summing n^s permutation choices and O(n^4) edit choices over s>=48 gives o(T) uniformly, using S<=1/2 and the lower bound for T.

The first moment and the first two Bonferroni terms now agree to o(T); normalize by U+T+D>=T. In the conditional event law one may assign the carrier arbitrarily on the negligible overlaps. This argument uses equality partitions, not the chromatic polynomial of the underlying unlabeled tournament, and does not claim an ordered directional-bias law such as [Fermat's gap localization](fermat_directional_palette_silent_swap_gap_localization_20261212.md).

## Replay

Exact inequalities for 4,104 paired integer palettes including boundary points, and direct calibration of the three-way tuning through a trillion-color uniform reference scale. The code evaluates the two-level moments without listing p colors.

```js
let checks=0;
for(let a=1n;a<=19n;a++)for(let b=0n;b<=17n;b++)for(let c=0n;c<=11n;c++) {
 const w=[a,a,b,b,c,c], Q=j=>w.reduce((x,y)=>x+y**BigInt(j),0n);
 const s=Q(1),p=Q(2),q=Q(3),r=Q(4);
 if(!(q*s>=p*p&&2n*q<=p*s&&r*r<=p*q*q&&2n*p<=s*s))throw Error("power-sum bounds");
 checks++;
}
const rows=[];
for(const [n,p] of [[1000,100],[10000,10000],[100000,1000000],[1000000,1e12]]) {
 const target=Math.log(p/4)/(n-3), f=u=>Math.log1p(3*u)-2*Math.log1p(u);
 let a=0,b=1/3;
 if(f(b)<target)throw Error("infeasible target");
 for(let k=0;k<70;k++){const u=(a+b)/2;if(f(u)<target)a=u;else b=u;}
 const u=(a+b)/2,q2=(1+u)/p,q3=(1+3*u)/(p*p);
 const tau=(q2-q3)/(1-q2);
 const U=(1-q2)*tau/(q2-q3), D=Math.exp(-(n-3)*f(u))/(4*(q2-q3));
 if(Math.abs(U-1)>1e-12||Math.abs(D-1)>0.01)throw Error("three-way weights");
 rows.push({n,p,u,U,D});
}
console.log({checks,rows});
```
