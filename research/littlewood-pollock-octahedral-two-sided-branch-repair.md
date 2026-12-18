# Reuse both sides of a discarded block: only log-log squared ladder misses

This extends the [one-sided recursive repair](https://github.com/eliottcassidy2000/math/blob/c866057b0579c7b24a0155f41f47c9f7a6773f23/research/weil-pollock-octahedral-discarded-branch-gap-repair.md), which gave O(X^(1/3)) residual misses. A second translation of the same previous repair fits on the *other* side, if the cap register is retained. The resulting policy has Θ((log log X)²) misses up to X, with an exact leading coefficient and no extra summand. It does not produce an eventually consecutive tail or a fixed slot count.

Put O(x)=(2x³+x)/3 and q(x)=O(x+1)−O(x)=2x²+2x+1. Stage j has a consecutive interval I_j=[C_j,C_j+L_j) at cap H_j, with one extra slot per stage. The old recurrence is

    C_j = C_(j−1) + O(H_(j−1)+1),
    H_j = max{h:q(h−1)≤L_(j−1)},
    L_j = L_(j−1) + O(H_j) − O(H_(j−1)+1).

Let E_j be the number still absent from the j-th hole under the policy below, G_j its unaltered width, and δ_j=q(H_j)−L_(j−1). Here 1≤δ_j≤4H_j. Use the same growth hypotheses as the previous note: L_j≍H_j³ and successive caps eventually at least double.

## The left copy and right copy

The last retained block I_(j−1)+O(H_j) ends at C_j+L_j. Therefore the *previous hole translated by O(H_j)* starts at the first position in the current hole. This is the overlooked left seam. The first discarded block I_(j−1)+O(H_j+1) starts δ_j later, has length L_(j−1), and is followed by the older hole translated by O(H_j+1), exactly as in the one-sided policy.

Into the current hole place (1) the previous repair translated by O(H_j), restricted to the first δ_j positions, (2) the first discarded block, and (3) the whole previous repair translated by O(H_j+1) on the right. These ranges are disjoint. Old repairs have cap at most H_(j−1)+1; H_j>H_(j−1)+1 eventually, so both translations append a fresh index and use exactly the stage-j number of slots. For finitely many initial steps that fail this cap test, fall back to the one-sided or original certified construction.

Let B_j⊆[0,δ_j) be the positions left blank on the left seam. Once

    δ_j ≤ δ_(j−1)+L_(j−2),

the left copy sees only the preceding left seam and the following already full discarded block. Thus exactly

    B_j = B_(j−1) ∩ [0,δ_j),     E_j = E_(j−1) + |B_j|.

The size condition holds eventually: H_j≍H_(j−1)^(3/2), while L_(j−2)≍H_(j−1)². All B_j are initial intervals of holes under this policy. Their lengths are eventually a constant μ≥1, since δ_j≥1 and the first site initially has no repair. Equivalently μ is the eventual running minimum of left seam widths, starting after the finite startup. The argument describes exactly what this selected branch policy misses, not what cannot be represented by some other choice.

Because log H_j=(3/2)log H_(j−1)+O(1), the stage at X is (log log X)/log(3/2)+O(1). The total misses through X, allowing an incomplete final hole, are

    μ/[2 log(3/2)²] · (log log X)² + O(log log X).

Each witness still costs one index from each of a decreasing geometric sequence of earlier caps, so total index remains O(X^(1/3)). The copy on the left is a marked displacement, not a free relocation of endpoints; compare the [pinned Petersen prism](https://github.com/eliottcassidy2000/math/blob/ef8f5a18d7dc9a190dcb207bf090fd7ff7d67279/research/harborth-petersen-pinned-prism-triangle-forces-third-crossing.md), where an analogous boundary change is forbidden and forces an extra crossing.

## A seed with μ=1

A sufficiently large fixed-slot consecutive octahedral seed of cubic length and cap H₀=O(seed length^(1/3)) is available by combining the four phase charts in the [fourteen-slot transfer](https://github.com/eliottcassidy2000/math/blob/67ac925bd287492e386cebb619ef261040eb1b/research/littlewood-pollock-fourteen-slot-half-step-all-octahedral-cube-phases.md). At fixed H their starts differ by O(H²), so they overlap on a common cubic-length interval before taking the union over residues. Trim that seed to L₀=q(2H₀)−1. Then H₁=2H₀, δ₁=1, and G₀>0 for H₀ large. For every j≥2 both cap and width tests now hold if H₀ was sufficiently large: L₁≍H₁³ with absolute constants by the recurrence, and H_j≥2H_(j−1) and L_j≍H_j³ propagate. The direct comparison δ_j≤4H_j≪H_(j−1)²≍L_(j−2) includes j=2 by L₀=q(H₁)−1. Hence μ=1 and E_j=G₀+j in this tuned seed. This is the smallest leading constant possible for this specific two-copy policy.

## Exact toy recurrence

For the older illustrative seed C₀=41,L₀=444,H₀=8, G₀=45, the first eight residual hole counts are 82,117,152,187,222,257,292,327. This does not say that its running minimum can never later fall below 35.

```js
const O=n=>(2n*n**3n+n)/3n,q=n=>2n*n*n+2n*n+1n;
let C=41n,L=444n,H=8n,E=45n,oldDelta=0n,olderLength=0n,m=null;
const expected=[82n,117n,152n,187n,222n,257n,292n,327n];
for(let j=0;j<expected.length;j++){
 let a=0n,b=2n*H+2n;
 while(q(b)<=L)b*=2n;
 while(b-a>1n){let k=(a+b)/2n;if(q(k)<=L)a=k;else b=k;}
 const h=a+1n,d=q(h)-L,c=C+O(H+1n),l=L+O(h)-O(H+1n);
 if(C+L+O(h)!==c+l||C+O(h+1n)!==c+l+d||
    c+O(h+1n)-(C+L+O(h+1n))!==O(H+1n)-L)throw Error("seam");
 if(j&&h>H+1n&&d<=oldDelta+olderLength)m=m<d?m:d;else m=d;
 E+=m;if(E!==expected[j])throw Error("count");
 [olderLength,oldDelta,C,L,H]=[L,d,c,l,h];
}
```
