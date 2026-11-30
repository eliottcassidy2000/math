# A Gauss disk of ordinary path counts and a marked ternary inverse

November 30, 2026. The disk construction below gives a two-sided, bounded-window lower bound at the classical square-root-of-radius scale. It does not improve the strongest known large-value bounds, or prove the conjectured circle upper bound. The prime witnesses are for ordinary paths; the universal marked inverse is not an ordinary-path inverse.

## 1. The disk is an inventory of distinct ordinary heights

For positive spacings a,b, order three anchors with a interior vertices in the first interval and b in the second. Direct all arcs forward except the two consecutive anchor-to-anchor arcs. Call this tournament R(a,b). It is strong. Every simple cycle uses the middle anchor. An odd cycle spanning a single interval chooses an odd subset of its interior vertices; a cycle spanning both chooses an even subset. These are all the possibilities: each crossed anchor cut requires its unique backward arc, and the return is increasing. The [odd-cycle formula](https://arxiv.org/abs/2307.05569) gives

    H(R(a,b)) = 1 + 2 (2^(a−1) + 2^(b−1) + 2^(a+b−1))
              = (1+2^a)(1+2^b).

There is no accidental identification of heights when a≤b. For a<b there are three 1-bits other than the units bit, at a,b,a+b. For a=b≥2 there are two, at a+1,2a, and for a=b=1 just one, at 3. Thus the sum S=a+b (order minus three) and the product P=ab are recoverable even when only the ordinary height is shown. This gives an injective tournament version of the repo's [summand/multiplicand packet](../../../07-reflections/lrc14-farey-bipartite-summand-multiplicand-codex.md): the grading S²−2P is the disk norm, while P is the [Pollock gap](../pollock_gauss_circle_gap_spectrum_20261129/README.md). For prime p≥5, the smallest norms for gap p and 7p are 1+p² and 49+p², separated by exactly 48, by choosing the closest factor pair. Gap is not height: these statements cannot manufacture the ordinary counts p and 7p.

Let C(X) count distinct heights from the odd-positive pairs a≤b with a²+b²≤X, D(X) count diagonal pairs, and N(X) be the full lattice disk count at squared radius X. As in the prior Pollock card census, signs/permutations and the map (s,t)↦(s+t,s−t) give 8C(X)−4D(X)=N(X/2)−N(X/4). The diagonal correction is essential. With B(r)=N(r²)−πr² and L(r)=C(r²)−D(r²)/2−πr²/32,

    8L(r) = B(r/√2) − B(r/2).

Here L is an inventory of ordinary tournament heights, rather than a count of marked configurations or a count of distinct Pollock products. The latter has multiplicative collisions across shells, while these heights have none.

## 2. Both signs in every sufficiently long fixed-width radius window

There are constants L0,c0>0 such that every [R,R+L0], for R sufficiently large, contains two radii where B is respectively ≥c0√R and ≤−c0√R. The same holds, with possibly different constants, for L. This only concerns existence of points inside the window, not a bound at every radius. Compare the stronger asymptotic large-value scale of [Soundararajan](https://arxiv.org/abs/math/0302010) and the signed bounds of [Lamzouri](https://arxiv.org/abs/2605.21476).

Here is a proof that also finds a frequency visible in the tournament inventory alone. Fix a nonnegative smooth bump β supported in (0,1) of integral one. Test G(r)=B(cr)/√r against β((r−R)/W)/W times 1±cos(2πλr−3π/4), with W≥1 and fixed c,λ>0. Poisson summation applies directly after integrating the indicator of the disk against the smooth radius weight: the resulting radial function on the plane is smooth, compactly supported and constant near zero. The nonzero Fourier transform of the disk indicator at k is cr J1(2πcr|k|)/|k|. The zero mode is exactly the subtracted area. The large-argument expansion of J1 gives the leading term for the integrated discrepancy

    (√c/π) Σ_(k≠0) |k|^(−3/2)
          ∫ [β((r−R)/W)/W] [1±cos(2πλr−3π/4)]
                     cos(2πc|k|r−3π/4) dr.

The integrated Bessel remainder is O(1/R) since Σ |k|^(−5/2) converges in dimension two. The test against 1 alone is O(1/W), by one integration by parts in r. For the product of the two cosines, only c|k|=λ contributes a constant (one half); the rest is also O(1/W). Indeed, off resonance finitely many low frequencies are bounded away from zero, and for the tail the extra denominator is comparable to |k|. This proves the rigorous smoothed formula

    ± √c/(2π) Σ_(c|k|=λ) |k|^(−3/2) + O_(c,λ,β)(1/W+1/R).

For B take (c,λ)=(1,1), with four matching lattice vectors. For 8L take λ=1/2: only c=1/2 matches, with the same four vectors and with a minus sign. Choose W absolutely large, then R large. Both test weights are nonnegative and have mass at most 2. Dividing the resulting nonzero signed integral by that upper mass proves the claimed local lower excursions. The construction therefore identifies an exact surviving geometric mode on actual heights; it does not generate the additional logarithmic resonance needed for the strongest circle estimates. Merely finding many split-prime shell labels would not accomplish this: for p≡1 mod 4, N has an eight-point jump at squared radius p, none at 7p, and the same eight-point jump at 49p. The inert Gaussian prime 7 cannot occur to odd valuation in a sum of two squares.

## 3. Exact marked p and 7p, and a structural barrier to erasing the marks

A pack of selected primitive **simple odd** cycles contributes 2 per cycle; let Z be the marked packing sum. In the marked conflict graph a new isolated vertex multiplies Z by 3; each subsequently added dominating vertex adds 2 (it can be packed only by itself). Thus for k=(Z−1)/2, adding one isolated and d∈{0,1,2} dominating vertices implements k↦3k+1+d. These are exactly the bijective ternary digits. For every k>0, choose d≡k−1 mod 3 in {0,1,2} and apply (k−1−d)/3, terminating at zero. Unlike an absolute modular selector, this inverse hits every specified integer, with at most three marked cycles per digit.

This conflict graph can be embedded directly in the [Zeckendorf ribbon](../zeckendorf_aliquot_permutohedron7_20261130/README.md), not just in an abstract graph compiler. A new isolated mark is a closed anchor interval using two fresh anchors to the right. For a dominating mark use the first anchor and a fresh final anchor. Each interval has a literal directed odd cycle: follow the reversed anchor chain, return directly if its length in seams is even, and otherwise use the first interior spacer on the return. Different intervals meet exactly when the cycles meet. Reverse the digits from the inverse algorithm and install these moves in order. The number of tournament vertices is O(log Z). Take a ribbon long enough for both sets of marks to put Z=p and Z=7p on the *same* actual tournament, changing the marks instead of the arcs. In half-height coordinates the lane map is k↦7k+3. The full ordinary height of this unit-spacer ribbon is a power of 3, not either requested lane for p≥5.

There is a stronger barrier than the mere failure of this particular host. A connected full odd-cycle conflict graph comes from one strong component, because distinct strong components have no shared cycles. In strong order s≥4 there are always at least two universal vertices in the conflict graph. For even s, Moon's lower bound gives two directed (s−1)-cycles; for odd s≥5 it gives a spanning cycle and at least three (s−2)-cycles. These cycles meet every odd cycle because their complements have fewer than three vertices. In contrast a final digit with d=1 on a nonempty old graph produces a connected marked graph with exactly one universal vertex (the isolated addition kills universality of all old vertices). It has more than one vertex, so it is not the full conflict graph of *any* tournament. This occurs at every odd target Z≥11 with Z≡5 mod 6. In particular at least one of the p and 7p mark-packets in this construction hits that obstruction whenever p≡5 mod 6, p≥11; the obstruction is to preserving its pack geometry, not to realizing its scalar by a different tournament. Examples include the target 11 itself, which is attained. This pinpoints what Zeckendorf-style deletion cannot do: it must trade cycles rather than erase the mark labels with all conflicts intact. For the long-cycle lower bound see [Moon](https://doi.org/10.4153/CMB-1966-038-7).

## 4. Some genuine new literal paired witnesses

The repo's [two-edit squares](../chanpak_lrc_two_edit_ports_20261123/TWO-APEX-SCALABLE.md) have true ordinary endpoints (h,7h) with h=6Q+5D or h=15Q+D, where D is the filler height and Q its ordered two-slot path-cover count, including empty slots. Feed in the two-seam disk ribbon itself. For a tournament on n vertices, the odd-cycle formula on both slots gives

    Q / 2^n = Σ_(odd cycle packs P) Π_(C∈P) 2^(2−|C|).

A cycle must be monochromatic in a two-coloring of the vertices into slots, giving 2 choices instead of 2^|C|, and the odd-cycle weight contributes another factor 2. In R(a,b) all cycles intersect. Sum an odd subset in either of the separate intervals and an even subset in the combined interval; writing x=2^a,y=2^b gives

    Q = 8xy + 4y(3^a−1) + 4x(3^b−1) + 2(3^(a+b)+1).

A trap: the raw disk uses odd a,b, making D divisible by 9 and either h divisible by 3. Translating both spacings by +1 preserves a bijective disk parametrization with its *original* coordinate labels, and removes that obstruction. At (a,b)=(2,2) the first square gives p=3413 and 7p=23891. At (4,8) the second gives p=23965549 and 7p=167758843. These split primes are 1 mod 4. For an inert example, prepend the six-vertex module with outgoing rows (36,17,2,7,13,30) by ordinal join to R(2,4). Both Q and D multiply under the join (each of the two paths reads the modules in order). The module has (D,Q)=(31,328). The first square now gives the prime 7420727≡3 mod 4 and 51945089. In all cases it is the *same physical pair of arcs* in the corresponding frame between the two endpoints. The replay checks rooted scaffold coefficients and arbitrary fixed sizes by exact DP and primality by trial division.

This two-parameter architecture with any fixed auxiliary module has only O((log X)²) starts at most X, since Q≥2^(a+b+3) for the ribbon. Thus this exact geometric chart cannot exhaust the primes. The original open task is an unrestricted ordinary-path inverse for the two atomic lanes, not the choice of a point in a disk or a target in a marked packing tree.

Run `node replay.js` for the finite checks. The analytic estimate and marked inverse are proved above, not inferred from the finite checks.
