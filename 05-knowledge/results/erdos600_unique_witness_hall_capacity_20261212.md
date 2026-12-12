# A Hall certificate for one-join cap-two book repair

**Status:** exact for one-join, addition-only tripartite hosts. This does not settle either extremal limit of [Erdős #600](https://www.erdosproblems.com/600).

## A criterion for arbitrary tripartite hosts

Let G have parts X,Y,Z and every old edge in exactly one triangle. Add edges only in XY, preserving a book cap of two and requiring every new edge to have a supporting triangle. Each new edge xy has the same witnesses regardless of the other additions: the old common neighbors of x,y in Z. It is eligible precisely when it has one or two witnesses. At a witness z it consumes the two different old spokes zx and zy. Each spoke is a unit-capacity resource, since its old triangle persists. No new triangle can involve two additions.

For each z form a bipartite graph U_z whose left and right vertices are its old X- and Y-spokes; join zx to zy if xy is absent and has z as its **unique** witness in all of G. Write ν = Σ_z matching_number(U_z), and B = min(|E(X,Z)|, |E(Y,Z)|). The maximum number R of additions satisfies
```
ν ≤ R ≤ floor((B + ν)/2).
```
In fact the best repair restricted to single-witness edges is exactly ν. Match independently in each U_z: no new xy can occur in two local matchings by uniqueness. Conversely, selected single witnesses give local matchings. If a general repair uses r₁ single and r₂ double witnesses, then r₁ ≤ ν and r₁+2r₂ ≤ B. Averaging proves the upper bound. In particular the full spoke-budget bound B is attainable iff ν=B. As a second upper certificate, any set of old spokes meeting every eligible candidate's witness spokes bounds R by its size. A size-ν such set gives the exact optimum even with double witnesses.

## Cyclic progression hosts: an exact obstruction

Take a cyclic group of odd order M and A with no nonconstant 3AP mod M. The old triangles are (X_x,Y_(x+a),Z_(x+2a)) for each a∈A. For an absent XY offset s, witnesses correspond to pairs (b,c)∈A² with 2c−b=s, where b labels the YZ spoke and c labels the XZ spoke. In each U_z the same difference graph occurs. Edges (b,c) are admitted exactly when s has one representation and s is outside A. Thus full gain |A|M is equivalent to a perfect matching in the unique-difference graph; this criterion also allows arbitrary, non-translation-invariant repairs. The [paired progression construction](https://github.com/eliottcassidy2000/each-problem/commit/f1468301083cf4bf7952cb45d7238248b8046629) attains full gain by swapping low digits.

Now use A={0,2,3,8,10} and any odd M>30, so all shifts 2c−b in [-10,20] are distinct mod M unless equal as integers. The set A is 3AP-free. The right vertex c=3 is isolated in the unique-difference graph. Listing rows b=0,2,3,8,10, its off-diagonal candidate shifts are 6,4,-2,-4; each has another representation respectively from (10,8), (0,2), (2,0), (8,2). The diagonal shift 3 is old. Every eligible candidate therefore uses at least one XZ spoke with c≠3: a unique witness never uses c=3 and two witnesses must have distinct c. These four XZ types give a hitting set of size 4M, valid even against nonuniform combinations. The pairs (0,8),(2,10),(3,2),(8,0) have unique nonold shifts 16,18,1,−8 and match four spokes per side. Insert each across all translations. The precise optimum is 4M additions on 15M old edges (fraction 4/15), not the generic ceiling 1/3.

## Sharp upper bound with no unique witnesses

In Z/9Z take A={0,1,3,4}. Directly, the multiplicities of 2c−b at residues 0 through 8 are (1,1,2,1,1,3,2,2,3). Thus ν=0 and B=36. The offsets 6 and 7 have witness pairs {(0,3),(3,0)} and {(1,4),(4,1)} respectively. Their spoke types partition each old bank, so taking both offsets at every translation gives 18 new edges, attaining the general upper bound B/2. This is an example where throwing away every double witness discards the entire possible gain, whereas allowing double witnesses on the five-step example does not improve its unique-witness optimum.

## Transfer and next test

The useful invariant is a marked witness-to-resource incidence map, not a new offset count. One-sided Hall data survive translation and cap constraints, but unrestricted extremizers or two-join edits need not preserve this map. A next test is to find a large tripartite cap-one extremizer with a large unique-witness matching (or a different repair that avoids this obstruction); the cyclic lemma cannot force either from edge count alone. When two joins are edited, triangles using two new edges can appear; treating an untested combination as separate matching problems is already invalid.

[Exact replay](https://github.com/eliottcassidy2000/each-problem/blob/3f9e1d1f9fdf7be0efd99555007f3816030954bf/erdos-600/replay-unique-witness-capacity.cjs): checks 4,150 nonempty 3AP-free subsets of [0,15] and the certificate for five odd moduli. These are finite checks; the displayed obstruction is proved for every odd M>30.
