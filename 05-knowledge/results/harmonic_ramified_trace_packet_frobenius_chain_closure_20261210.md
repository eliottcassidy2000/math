# A ramified trace packet admits Frobenius only after the whole p-chain is present

December 10, 2026. The [pairwise unramified glue](harmonic_weighted_chart_glue_frobenius_overlap_contractions_20261210.md) has a square-zero special-fibre defect and lifts indexed by depth contractions. The actual [ramified cyclotomic boards](real_cyclotomic_multichart_gluing_exact_smith_20261210.md) carry higher Newton digits; they are not rings defined by pairwise congruences. On a pure odd-p tower one can nevertheless classify Frobenius lifts exactly. This gives a closure rule, not merely a resultant condition.

Let p be odd. Write t_0=2, and for j≥1 let t_j=ζ_(p^j)+ζ_(p^j)^(-1), with compatible primitive roots. Let f_j be the minimal polynomial of t_j over Q_p, including f_0=t−2. For a nonempty subset I of nonnegative levels, set
    A_I=Z_p[t]/prod_(j∈I) f_j(t),    a=max I.
A Frobenius lift is a unital Z_p-algebra endomorphism inducing x↦x^p on A_I/pA_I. Then:

* For p≥5 a lift exists exactly when I={0,1,…,a}; it is unique.
* For p=3, the same is true if a≥2. For a≤1, either singleton has the unique identity lift since it is Z_3; the pair {0,1} has two lifts, collapsing to either rational chart.
* In every full chain with unique lift, the lift is the Chebyshev trace map t↦D_p(t), where D_n(z+z^(-1))=z^n+z^(-n). On level j≥1 it reads level j−1, and fixes level 0. Its composition reaches the constant chart after exactly a iterations if a≥1.

## The coordinate valuation forces a downward step

The generic board is the product of fields K_j=Q_p(t_j), of degrees d_j=p^(j−1)(p−1)/2 for j≥1, with degree-one K_0. They are totally ramified, and v_p(t_j−2)=1/d_j since t_j−2=(ζ−1)²/ζ. These assertions follow from the p-power cyclotomic Eisenstein polynomial after shifting ζ by one, and the quotient by inversion. Each chart image of the generator under a ring map must be a root of the board polynomial in K_j, hence is some conjugate of t_i with i∈I and i≤j. The only repeated degree is p=3 at levels 0 and 1, both already rational.

A Frobenius lift requires its generator image x_j to satisfy
    x_j−2 ≡ (t_j−2)^p  mod p O_(K_j).
When d_j>p, the right-hand valuation p/d_j is below 1 and must be the exact left-hand valuation. This forces i=j−1, since 1/d_i=p^(j−i)/d_j. When p≥5 and j=1, the right side is zero mod p and the level-one root has valuation <1, so only the level-zero value 2 is possible. At j=0 the only available rational root for p≥5 is 2.

Furthermore distinct traces at one primitive level i do not agree mod p if p≥5, or if p=3 and i≥2. In fact for distinct traces indexed by units k,h,
    (ζ^k+ζ^(−k))−(ζ^h+ζ^(−h))
      = (ζ^k−ζ^h)(1−ζ^(−k−h)).
Both exponents k−h and k+h are nonzero modulo p^i, and at least one is a unit. Using v_p(1−ζ_(p^r))=1/[p^(r−1)(p−1)] bounds the valuation by
    (1+p^(−(i−1)))/(p−1),
which is below one in those cases. Now D_p(t)≡t^p mod p as polynomials, by substituting t=z+z^(−1) and using the binomial rule. Thus in all these charts the necessary downward trace is exactly D_p(t_j), not another conjugate. For p≥5 this proves uniqueness and forces every lower level to be present.

## The only ambiguity at p=3 is killed by the shared mark

At p=3 the same argument forces x_j=D_3(t_j) on every selected level j≥3. At level 2 we have d_2=3, so the mod-p condition allows just the rational values 2 and −1 if present (the level-two roots themselves have valuation 1/3 after subtracting 2). Each rational chart 0 or 1 likewise can only select one of these two roots. Compare the putative lift to the polynomial D_3 on the entire selected board. Their difference is divisible by 3 *in the glued ring*, even if D_3 does not happen to preserve the selected packet. Divide by 3 before making any chart reductions. Since all t_j reduce to 2 modulo their normalization maximal ideals, **any board element has the same residue in all charts**.

For levels 0 and 1, D_3 gives 2, so the divided difference has residue 0 or −1. At level 2, D_3 gives −1, so it has residue 0 or +1. At any higher chart the residue is 0 by the valuation proof. If the maximal level is at least 3, the common residue is therefore 0. If the maximal level is 2, at least one rational chart must be present, since otherwise no allowed root is available for its image. The possible residues at the rational and level-two charts intersect only in zero in F_3. In either case x_j=D_3(t_j) everywhere. This forces the whole lower chain and proves uniqueness. At a≤1 the two rational charts, when both present, are the depth-one fibre product, giving the two choices already classified in the unramified model.

## Exact height of the nilpotent transport

For a full chain D_p sends every root of the board polynomial to another one of its roots, so the polynomial defines an integral endomorphism. On the special fibre A_I/pA_I≅F_p[u]/u^D, u=t−2 and D=(p^a+1)/2, it sends u to u^p. For k<a, u^(p^k) is nonzero; after a iterations every generic root has reached level zero. Thus the ramified board has a genuine higher Frobenius transport, unlike a square-zero defect. Its full p-chain is forced by integral compatibility rather than supplied as an optional resolution.

This is a local model over fixed trace orders. It does not construct an absolute shtuka, and does not replace the independent conductor or weighted trace readings for arbitrary packets.
