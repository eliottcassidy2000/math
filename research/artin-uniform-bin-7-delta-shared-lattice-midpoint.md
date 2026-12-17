# A shared lattice midpoint lowers the original Artin uniform-bin estimate to 7Δ

**PROVED from the pinned source; no Lean patch.** This refines [the exact translated-profile 8Δ proof](https://github.com/eliottcassidy2000/absolute-shtuka/blob/3372af9ce4a190f91ca9004bee9ba596a6e23156/research/artin-uniform-bin-8-delta-exact-bin-mass.md), keeping its local coefficient 640, the same uniform grid, a single normalizer, and the same arithmetic hypotheses.

Let h=Δ, and write x_s=sη−a for the legal starts in a bin with left endpoint a=rh. [M39422's defining filter](https://github.com/Deicyde/alpoge-dec14/blob/97456339ecfa53d170bb67810b5134415d4f9598/Arithmetic/project-zeros/src/P/M39422.lean#L12-L14) selects the entire interval of η-spaced starts in [0,h−β−η], shifted by −a. The finite range bound does not truncate any of them, since sη≤a+h−β−η and a≥0. Let μ be the midpoint of its first and last locations. Because neither end loses a full lattice cell,

    (h−β−2η)/2 ≤ μ ≤ (h−β)/2.

An interval of legal starts is nonempty by the pinned positive-profile bound. Reflection around μ exactly preserves its finite lattice. Put C=cosh((h−β)/4). Reflection and the support width yield the two simultaneous bounds

    avg exp(x_s/2) ≤ exp((h−β)/4) C,
    avg exp(−x_s/2) ≤ exp(−(h−β−2η)/4) C.

Indeed, dividing either average by exp(±μ/2) gives the average of cosh((x_s−μ)/2), whose argument has absolute value at most (h−β)/4. Although the bins can have different lattice phases, these two bounds use the same range of possible midpoints.

## The last full step pays for lattice phase

The same pinned support condition used in the 8Δ calculation says each nonzero microcell of the translated profile is a *full* interval of length η ending at or before β. The mean damping exp(−v/2) on each such interval is at least

    exp(−β/2) F,    F=expm1(η/2)/(η/2).

This bound comes from the last possible interval [β−η,β] rather than the point β. Therefore the exact translated mass argument replaces both the probability factor and the tolerance factor of the 8Δ proof by their old values divided by F.

In its notation take the common probability cap q using the first average bound, and bound the tolerance factor r using the second. Their normalized product satisfies

    qr ≤ exp(β+η/2) C² / (160 F²)
       ≤ exp(β) cosh²((h−β)/4) / 160,

because exp(η/2)/F² = [(η/4)/sinh(η/4)]² ≤ 1. The multiplier q is still common to every bin and group element; only the estimate chosen for it changes. If desired, take the minimum of this cap and the old valid cap exp(h/2)/20, which preserves the earlier remainder estimates and can only lower the product.

For fixed h≤1/4 the last bound increases in β: the logarithmic derivative is 1−tanh((h−β)/4)/2>0. Using β≤h/4, it is at most exp(1/16)cosh²(3/64)/160. With the [819/500 positive envelope sum](https://github.com/eliottcassidy2000/absolute-shtuka/blob/bc9c330a8b3f4aa1e7898a5991757939aad7dc5c/research/artin-uniform-bin-447-delta-trapezoid-kernel.md), the normalized coefficient is at most

    4 (819/500) exp(1/16) cosh²(3/64) < 7.

For an exact comparison, exp(1/16)<10645/10000 (sum through degree four; bound the tail by its first term times 96/95) and cosh(3/64)<10011/10000 (use the first three even terms and a geometric upper bound on the remaining tail). Substitution gives a rational upper bound strictly below 7. The 8Δ proof's standalone and damped-mass coefficients are below 7 already: (25/4)(exp(h/2)/20)² and exp(h), respectively. This proves the claimed 7Δ bound in the original form.

The improvement uses the reflection of the **same discrete start lattice** and an exact integral within any last permitted microcell. It neither assumes that different bin phases match nor varies the arithmetic normalizer from bin to bin. It does not change the arithmetic hypotheses or prove a new Artin or shtuka theorem.
