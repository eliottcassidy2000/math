# Named layer tomography for signed cycle strips

Extend the [negative-seam Smith calculation](https://github.com/eliottcassidy2000/math/blob/e8b5f0d58b0bc09e8ba7d978a178dd7a60594379/research/koizumi-negative-cycle-fold-and-smith-defect.md) and complement the [positive-seam Smith calculation](https://github.com/eliottcassidy2000/math/blob/3ac6b7fecbece3a15f4487583b3afa1f645980a5/research/koizumi-positive-cycle-complete-smith-form.md). Here a physical read means reading the binary values on the relevant shore in a specified layer. It does not mean evaluating a new arbitrary linear functional.

Let the even cycle length be h=2m≥4, the boundary height n≥3 odd, and d=gcd(h,n), t=m/d. Work on either single shore of the modulo-two kernel. Signs of the seam vanish over F₂. Then:

- The seed in layer 1 is a length-d even-weight binary word, repeated t times. This gives a canonical coordinate description once the starting vertex and direction are marked.
- The common blind dimension of a nonempty bank I of whole layers is gcd(d,{i:i∈I})−1. In particular a single layer i suffices iff gcd(d,i)=1. Several individually blind layers can recover the word jointly: h=30, n=15, I={3,5}, for example.
- If d>1, the maximum minimum distance of reads from two distinct complete layers is **4t**, attained by layers 1 and 2. Those two layers correct up to 2t−1 adversarial corrupted physical reads; no pair of whole layers can guarantee more. In the smallest-repeat case t=1, layer 1 alone detects but cannot correct one error, whereas the pair corrects it.

## Proof

Write S for the cyclic shift on the h positions. For the full adjacency equation over F₂, v₀=vₙ=0 and vᵢ₊₁=(S+S⁻¹)vᵢ+vᵢ₋₁. The Laurent solution is vᵢ=S^(1−i) gᵢ(S²)v₁ with gᵢ(y)=1+y+⋯+y^(i−1). The prefactor only relabels sites on the shore. Under the identification by stride two the boundary condition is gₙ(y)x=0 in F₂[y]/(y^m−1). As n is odd, gcd(gₙ,y^m−1)=g_d. The kernel therefore consists exactly of x annihilated by g_d: equivalently d-periodic words with even parity on one period. (One direction uses (y−1)g_d=y^d−1; on a periodic vector, applying g_d computes a period sum.) This description is also the d−1 free mod-two directions on the positive seam, but pay attention: it does not distinguish free generators from order-two torsion.

On the period, joint blindness is annihilation by gcd(y^d−1, gᵢ for i∈I) on the even-weight subspace. The polynomial y^d−1 is squarefree and that subspace omits the single root 1. At any remaining d-th root ζ, gᵢ(ζ)=0 iff ζ^i=1. This leaves gcd(d,{i:i∈I})−1 roots with multiplicity one and proves the dimension formula.

Every nonzero period has weight at least two. Its adjacent XOR g₂(y)x also has weight at least two, because an odd-length nonzero even-weight word is not constant and thus has at least two cyclic transitions. A seed consisting of two adjacent ones attains both lower bounds. Moreover the seed 1+y gives gᵢ(y)(1+y)=1+y^i on *every* layer, hence physical weight at most 2t on each. It supplies a simultaneous upper witness against every choice of two layers, even repeated recommendations of different blind layers. This argument concerns the code of kernel words, not sign decoding between the two integer seams.

## Check / historical draws

Direct XOR layer recurrence on every even h=4,…,28 and odd n=3,…,31 reproduced the boundary condition for every even period word, the optimal distance of the first pair, and all single- and two-layer blindness counts (195 boards, 30,680 pairs). Replay: enumerate masks 0 through 2^d−1 of even popcount; place bit (j/2 mod d) at even positions j of v₁, zero elsewhere; update v₀,v₁ by the recurrence; count distinct (vᵢ,vⱼ) and check cardinality 2^(d−gcd(d,i,j)). For distance, minimize wt(v₁)+wt(v₂) over nonzero masks.

- The atlas [rooted-cycle observation](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/rooted-cycle-observations/README.md) suggested keeping named coordinates and checking distance rather than cardinality alone. Its observation graph is a line graph; the strip counterpart is the cycle transition operator, not a tournament isomorphism.
- The October [frieze audit](https://github.com/eliottcassidy2000/math/commit/096df1601dbeb58f09e5453c0204d38eb822a64b) distinguishes a chosen slice from all marks. Here the exact lost subspace of a slice is the common-root space; it shrinks by gcd when another slice is read.
- The July [toothpick closure reservation](https://github.com/eliottcassidy2000/math/commit/f93dacdf4537de13d27f61646e8d7b3ec542ffca) is not a proved result. Its proposed worst-case terminal-certificate rule suggests a common adversarial witness; the universal adjacent pair above supplies one here with no assumption from that project.
- The June [Hurwitz–Markov–Pell carrier](https://github.com/eliottcassidy2000/math/commit/b6f47c89e5b1fc3dd52141b28659a6c0a7fbeeaf) is a proposed bookkeeping analogy, not a proof transfer. Here the small quotient d is genuinely sufficient for reachable words, but the discarded scale t is essential to the physical error budget.

For Gilbreath, the useful question is which two *named* rows separate competing parity seeds before integer folding. The periodic-strip distance proof does not track any `|a−b|` comparison or prove that a heated prime row cools.
