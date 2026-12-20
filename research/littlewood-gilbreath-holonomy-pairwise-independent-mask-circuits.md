# Pairwise independent palette masks can have an exact higher-order circuit

[The two-mask formula](https://github.com/eliottcassidy2000/math/blob/3cfb20d8cddd73dac91fe845f0c8a8aa1cae415c/research/heraclitus-gilbreath-holonomy-two-mask-correlation.md) makes forest overlap sufficient for independence. It does not justify a product law across a bank. Here is an exact obstruction of every order, a full characterization for the common-terminal path construction, and a linear criterion for arbitrary masks in the regular elementary-abelian case. These are randomized palette-wheel models, not estimates about consecutive primes.

## Circuits of masks along common-terminal paths

Take internally disjoint paths P_i joining two fixed terminals. Orient them the same way, and give every underlying edge an independent uniform group label in a finite group Γ, with inverses for reverse traversal. The ordered path products U_i are independent uniform in Γ. Let X be a finite Γ-set, and χ(g) its fixed-color count. For an edge ij of a simple auxiliary graph H on path indices, read the palette count on the mask P_i ∪ P_j, normalized to ignore all vertices outside the mask. A start color determines all the others, so the read is

    Z_ij = χ(U_j^−1 U_i).

Every pair of masks intersects in at most one path, hence is independent by the forest-overlap theorem. More generally any forest in H gives joint independence: rooting the forest makes the map from vertex labels to root labels and oriented edge ratios bijective, so the ratios are independent uniform.

Now take a simple cycle C of length q in H. Write the permutation character as χ=Σ_ρ m_ρ χ_ρ, where d_ρ is the irreducible degree. With normalized group convolution,

    E ∏_(ij in C) Z_ij = χ^{*q}(1) = Σ_ρ m_ρ^q d_ρ^(2−q).

Indeed the q edge ratios have uniform law subject to their cyclic product being 1. The normalized character identity χ_ρ*χ_σ=δ_(ρσ)χ_ρ/d_ρ follows from character orthogonality (see [representation theory notes](https://www.math.purdue.edu/~adebray/lecture_notes/m392c_RT_notes.pdf#page=16)); iterate it and evaluate at the identity. The product of individual means is only the trivial term m_triv^q. Additional terms are strictly positive whenever the action on X is nontrivial. Thus the *whole* bank is jointly independent iff H is a forest, unless the palette action is trivial. The girth of H is exactly the least order at which joint independence can fail: fewer reads always form a forest, and a shortest cycle witnesses the positive excess. This makes arbitrarily high-order dependence possible even though every two masks have a forest overlap.

Example: Γ=S₃ on its three colors has permutation character 1+χ_std. The cycle moment is 1+2^(2−q). For the theta graph (q=3) the three normalized reads each have mean 1 and are pairwise independent, but their product has mean 3/2. The following exact loop computes the q=3,4,5 checks. For a cactus auxiliary graph, the same formula multiplies across cycle blocks: upon conditioning on the label at any cut vertex, the connected branches use independent vertex labels and their ratio laws are unaffected by that conditioned label.

```js
const S=[[0,1,2],[0,2,1],[1,0,2],[1,2,0],[2,0,1],[2,1,0]];
function count(q){
 let sum=0,total=0;
 const read=(x,y)=>x.reduce((n,v,i)=>n+(v===y[i]),0);
 function rec(a){if(a.length===q){total++;sum+=a.reduce((z,x,i)=>z*read(x,a[(i+1)%q]),1);return;}for(const x of S)rec([...a,x]);}
 rec([]);return {sum,total,mean:sum/total};
}
for (const q of [3,4,5]) console.log(count(q));
```

## Arbitrary masks with a regular additive palette

Let Γ=F_p^d act regularly on the palette, with d≥1. Pad each mask's cycle space C_i over F_p with zeros to the common base edge coordinates, using one orientation everywhere. Its compatible coloring count is either zero or the deterministic Γ-size to the power of the number of components. It is nonzero exactly when the uniform edge labels annihilate C_i: tree propagation produces a unique coloring once the root color is chosen in every component. Hence for any nonempty subset I,

    Pr(all selected counts are nonzero) = p^(−d dim(Σ_(i in I) C_i)).

Consequently the full bank of counts is independent exactly when its cycle spaces form an internal direct sum. The joint-to-product ratio is p^(d(Σ dim C_i−dim Σ C_i)). Pairwise tests see only pairwise zero intersections, not this defect. A theta graph gives three one-dimensional spaces, each pair disjoint, with sum of dimension two. For the common-terminal circuit, the auxiliary cycle is exactly that missing linear relation among the sign-transport masks.

The old [labeled holonomy read](https://github.com/eliottcassidy2000/math/blob/138327c8dcc0e53bd1f2ef20f0417f33fee490f6/research/gilbreath-one-count-labeled-holonomy-partition.md) keeps individual names. Here the name of a whole minimal circuit is necessary to distinguish a jointly independent bank from one with identical lower-order marginals. No law of independent prime signs follows.
