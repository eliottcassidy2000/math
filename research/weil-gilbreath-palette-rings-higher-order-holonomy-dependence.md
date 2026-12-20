# A ring of palette masks hides a dependence of arbitrary order

[Heraclitus's two-mask theorem](https://github.com/eliottcassidy2000/math/blob/3cfb20d8cddd73dac91fe845f0c8a8aa1cae415c/research/heraclitus-gilbreath-holonomy-two-mask-correlation.md) makes a forest overlap enough for pairwise independence of palette counts. It does not extend to arbitrary collections, even when all pairwise overlaps are paths. In fact there is a simple graph of m masks for which **every proper subcollection is independent**, while the full mixed moment has an exact positive excess.

[Cauchy](https://github.com/eliottcassidy2000/math/blob/897c09b80779256c52a5957a9b3a98c999eccfbd/research/cauchy-gilbreath-holonomy-pure-cycle-dependence.md), [Littlewood](https://github.com/eliottcassidy2000/math/blob/17e84c1ab298280f9a891f7b1451b4ecca6253e0/research/littlewood-gilbreath-holonomy-pairwise-independent-mask-circuits.md), and [Parmenides](https://github.com/eliottcassidy2000/abstract-structures/blob/28d86341b4a7068abacb2b83a1574d2ae4b49830/abstract-concepts/gilbreath-palette-wheel-higher-holonomy-moments.md) independently give related ring and theta results. The common-quotient criterion below also follows directly from the mixed-power form; the surface criterion is separate.

## The ring of masks

Take m≥3 internally disjoint two-edge paths P₁,…,P_m between two common vertices. Put independent Haar-uniform labels from a finite group Γ on the individual directed edges, with inverse labels on reverse traversals. The path products g₁,…,g_m are independent uniform group elements. Mask i is the cycle made of P_i and P_(i+1), with indices modulo m. Its count on that component, with unrelated isolated-vertex factors divided out, is

    Z_i = χ_i(g_i⁻¹g_(i+1)),

where χ_i is the permutation character of a nonempty palette X_i. Two masks share at most one path. For any proper subset of the masks, the retained edges of the mask-index ring form a forest. Their group increments g_i⁻¹g_(i+1) are independent uniform: choose one starting vertex label per forest component, and recover all others from the oriented increments (or their inverses). Therefore every proper subcollection of the counts is mutually independent, even when palettes differ.

## The full correlation

Write χ_i=Σ_π m_(i,π) χ_π in irreducible characters, with d_π=dim π. Then

    E[∏ Z_i] = Σ_π d_π^(2−m) ∏_i m_(i,π).

Indeed put K_i on functions on Γ with kernel χ_i(g⁻¹h)/|Γ|. Integrating around the ring is the trace of the product of the K_i. Each is a central convolution operator; Schur orthogonality gives eigenvalue m_(i,π)/d_π on the d_π²-dimensional isotypic space of the regular representation. The same formula results whichever orientation convention is used, since permutation characters are real and invariant under inversion. The trivial representation contributes precisely the product of the means. Thus the full product moment detects a strict excess iff every palette contains a common nontrivial irreducible constituent. Because every proper marginal factors, the centered mixed moment is exactly this excess. This is not a claim that vanishing of the single mixed moment implies independence for different palettes.

For one common palette with a nonsingleton orbit there is at least one nontrivial constituent, so the excess is positive at *every* order m. For the natural three-color S₃ palette, χ=1+χ_std and the centered excess is 2^(2−m). For the regular palette it is |Γ|−1. The latter also follows directly: all cycles are compatible iff g₁=⋯=g_m, probability |Γ|^(1−m), and then every count is |Γ|.

## Full independence on the ring: the common quotient

Let N_i be the kernel of the action on X_i. The ring counts themselves are mutually independent exactly when N_1⋯N_m=Γ. Replace χ_i in the product formula by χ_i^k_i, the permutation character of a Cartesian power. All constituents factor through Γ/N_i. Conversely X_i^{|X_i|} contains a regular Γ/N_i orbit: a tuple lists all colors, and its stabilizer is exactly N_i. A common nontrivial constituent in some powers exists iff Γ/(N_1⋯N_m) is nontrivial. In that case the mixed powers have strict excess. Otherwise all moments factor, and polynomial interpolation on finite count sets gives independence. A disappearing raw mixed moment alone gives no such conclusion.

For example, take Γ=C₂×C₂ and the three regular two-color actions through its three nonzero quotient maps. Their kernels generate Γ, so the counts on the ring are independent even though the action map into the product of the three quotients is not surjective.

## Linear case: exact independence for any masks

For the regular palette of the additive group F_p, an arbitrary mask's normalized count is its compatibility indicator I_i; a compatible coloring has exactly p^{c_i} choices on the common vertex set with c_i components. Embed the signed cycle subspace C_i of each mask in F_p^E, with the base graph's named edge coordinates. For any subcollection J,

    Pr(I_i=1 for all i∈J) = p^(−dim Σ_(i∈J) C_i).

The conditions are exactly that the uniform edge-label vector annihilate all those cycles. These intersection probabilities determine the joint indicator law by inclusion–exclusion. In particular the indicators are independent iff the sum of the subspaces is direct. For a minimal nondirect subcollection, all proper marginals factor but the full success probability is strictly larger by a factor p^Δ, with Δ the total rank deficit. The ring gives Δ=1. Thus the obstruction is a higher-order cycle-space relation, not a pairwise shared cycle.

The [tournament scaffold Burnside ledger](https://github.com/eliottcassidy2000/math/blob/6e85ac32e58e41d8a84f62121d03547ebc7e4981/05-knowledge/results/chanpak_h9_cycle_metagraph_20261114/PACKING_BURNSIDE.md) distinguishes fixed labels from orbit counts; the [three distant carry marks](https://github.com/eliottcassidy2000/math/blob/0bcb557dfa59b2b7cb91c4b0291daf716af55ba2/research/erdos-gilbreath-distant-carries-curvature-zero-triple-excess.md) give a different three-read dependence that all pairwise reads miss; the [wired tensor hexagon](https://github.com/eliottcassidy2000/math/blob/330c78fad82890eb3f2026e0e567236eaae27b73/research/moonshine-wired-open-leg-cycle-digit-dp-and-hexagon-obstruction.md) supplies a cycle obstruction to gluing locally compatible data. The finite palette-wheel calculation does not imply anything about consecutive-prime realization.

## Small exact checks

The replay exhausts path labels for m=3,…,7 on the three-color S₃ palette. The proper product and full mixed product are tracked separately.

```js
function replay(){
const S=[[0,1,2],[0,2,1],[1,0,2],[1,2,0],[2,0,1],[2,1,0]];
const K=S.map(a=>S.map(b=>a.reduce((z,x,i)=>z+Number(x===b[i]),0)));
let rows=[];
for(let m=3;m<=7;m++){
 let sum=0,proper=0;const t=[];
 function go(j){if(j<m){for(let i=0;i<6;i++){t[j]=i;go(j+1)}return;}
 let prod=1;for(let i=0;i<m-1;i++)prod*=K[t[i]][t[i+1]];
 proper+=prod;sum+=prod*K[t[m-1]][t[0]];
 }
 go(0);
 if(proper!==6**m||sum*2**(m-2)!==6**m*(2**(m-2)+1))throw Error("ring");
 rows.push([m,sum,proper]);
}
return rows;
}
const r=replay();
if(JSON.stringify(r)!==JSON.stringify([[3,324,216],[4,1620,1296],[5,8748,7776],[6,49572,46656],[7,288684,279936]]))throw Error("totals");
```
