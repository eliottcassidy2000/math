# Laurent inversion plus interval replacement bounds the multicover alphabet

Hardy's [ordinary Laurent gap](https://github.com/eliottcassidy2000/math/commit/a54750b3463dc5cfd3f0fdef915edd6d65ecd79c) gives a uniform positive surcharge for nonsaturating multiplicities, but a fixed-period solution need not optimize over periods. The [inverse-motif sampling dictionary](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/two-contact-inverse-motif-covering-and-pair-repair.md) and Bollobás–Janson–Riordan's [translate covering](https://arxiv.org/abs/0910.3815) suggest reducing to a minimum-mean cycle. The point here is to make one finite alphabet work for **every** multiplicity after subtracting the uniform layers. This determines eventual surcharges by a finite graph even when counting saturation fails. It does not require any model of the actual prime gaps.

## Theorem

Let a family of integer motifs have minimum cardinality h and, after translating each separately, lie in [0,D] with minimum 0. Write the smallest motifs as linear shift operators B_j, 1 ≤ j ≤ J. Assume their ordinary polynomials have **no common complex unit-circle zero**. For the optimum periodic nonnegative integer m-fold cover density θ_m, each residue class r modulo h has a computable finite directed graph that works for all m=qh+r: clip its alphabet below at −q and apply the additional, explicitly q-dependent constraints from larger motifs. In particular, θ_(qh+r)−q is eventually exactly constant and rational, with an explicit cutoff and bounded optimal period.

The claim also holds for the signed problem on the smallest motifs alone, with no clipping. Every optimal mean here is the infimum over all periods, not a claim about all finite-period optimizers.

## Bounded correction lemma

Take 0≤r<h and D≥1; the span-zero case is immediate. Subtract q to write the tape as integers x of mean θ_m−q, with x≥−q. Constraints of the smallest motifs become B_j x≥r, and those of any larger motif of size k become Bx≥r−q(k−h). The signed variant just retains the smallest constraints and drops x≥−q.

There are absolutely summable real Laurent kernels g_j with Σ_j g_j B_j=1: take a polynomial Bézout identity for the gcd, then divide by the gcd using its Laurent inverse on an annulus containing the unit circle. Fix any computable rational upper bound G≥Σ_j ||g_j||₁. It can be certified with the geometric-series residual test in Hardy's note, applied to the gcd. The inverse equation for the centered variables is
```
s_j = B_j x − r ≥ 0,  x − r/h = Σ_j g_j*s_j.
```

Choose L≥max(D+1,4J hD(D+1)G), rounded up. On a fixed period n>3L+2D take a minimum-weight cover. Such a cover exists even in the signed problem: its total minimal-motif slack is J(h Σx−nr), making the integer objective bounded below on the nonempty feasible set. Let M be the maximum of Σ_j s_j summed over L consecutive sites. The inverse shows that for **every** length-L window,
```
Σ |x_i − r/h| ≤ G M.
```
This uses the nonnegativity of each slack and is valid with periodic indexing.

Fix a central length-L window attaining M, from w to w+L−1. Choose a left end a in [w−L,w−1] and a right end b in [w+L−1,w+2L−2]. Averaging separately, the absolute values of the D old tape entries just outside each end can be made to sum to at most D(r/h+GM/L) on each side. Indeed each of the D offsets sees a full length-L window as the end moves. Let E_left and E_right be those two actual sums. Note that the interval [a,b] has length t with D<t≤3L and contains the central window.

Replace the inside of [a,b] by ones, raising its first D entries to r+1+E_left and its last D entries to r+1+E_right, or to the maximum where the guards overlap. For r≥1 one can instead set them to r+E_left and r+E_right; use that sharper choice below. For either choice all crossing rows have a guard value and cannot see both outside strips, and every interior row has sum at least its size. Thus the replacement is feasible for **all** motif constraints and for the lower clip. No rows change outside [a−D,b].

Use r≥1; for r=0 the zero correction is optimal by counting. In the padded row interval [a−D,b], each tape entry occurs at most h times per smallest motif. The total new smallest-motif slack in that interval is at most
```
J[(h−r)t + 2hD(r−1) + h(D+1)(E_left+E_right)].
```
The interior ones cost at most ht per motif, the two guards cost at most 2hD(r−1)+hD(E_left+E_right) above that, and the outside contributions cost at most h(E_left+E_right). We took away at least rt when subtracting the demands. By optimality, the old total slack in that interval cannot be higher than the new total: on the entire period a change in total slack is exactly Jh times the change in total tape weight. Since the old slack there includes the central M,
```
M ≤ J[3L(h−r) + 2hD(r−1) + 2D(D+1)r]
      + (2JhD(D+1)G/L) M.
```
The last coefficient is at most one half. With
```
M0 = 2J[3L(h−r) + 2hD(r−1) + 2D(D+1)r],
```
we obtain −R≤x_i≤R for R=ceil(r/h+GM0) by evaluating the same inverse pointwise. The sign-specific sharper interval is [ceil(r/h−GM0),floor(r/h+GM0)].

## Exact finite reduction

Use vertices storing the last D entries in the bounded correction alphabet. An edge appends a value, verifies each local motif condition, discards the oldest value, and has weight the appended value. The minimum cycle mean is the exact minimum after subtracting q. The graph cannot improve on an actual periodic cover. Conversely, every candidate period can be repeated to arbitrarily large n, and on such a period a minimizer stays in the proven alphabet. A shortest optimal cycle is simple, so its length is at most the number of vertices. As in the ordinary translate-cover graph, clipping a finite interval at its ends (or closing by a guard of length O(D)) changes only a bounded boundary cost for each fixed m.

Once q≥R and q(k−h)≥r+kR for every larger motif size k, even the larger-motif constraints are automatic throughout the bounded alphabet; the graph and mean are then literally independent of q. A family may lack common unit-circle zeros even if its individual polynomials have many. A family with a common neutral mode is not covered by this proof.

For {0,1,3}, Hardy's G=7457/(3·809) gives L=443 and corrections in [−16480,16481] for r=1, [−8571,8572] for r=2. These are very conservative: the theorem makes the entire palette finite and proves exact stabilization, but does not evaluate those two enormous mean-cycle instances. Direct searches on the signed cube [−7,7] preserve the familiar upper constructions 00011 and 0111, which suggests the sharp two rates but is not a proof for the full alphabet. The useful distinction is between proving a uniform gap, making that gap exactly decidable, and actually pricing it in a small certificate.
