# Three-edge subdivisions of triangle-free subcubic cores, including all square overlaps

The [paid-seam exchange](https://github.com/eliottcassidy2000/math/blob/88ce640f4563f6c16cc600f77696ee648564faf4/05-knowledge/results/hadamard_erdos23_pentagon_square_overlap_paid_seam_exchange_20261211.md) closed the square-overlap edge-only case and the physical case for minimum odd length at least five. For subcubic cores, two different fractional hub ledgers now close the remaining three-edge case. For a triangle-free subcubic core and private odd subdivision paths of lengths at least three, the weighted cut bill is at most W²/225. If the physical odd girth is 15 this is the exact Erdős #23 denominator, sharp on a balanced lifted pentagon. Uniform odd subdivisions of all lengths ≥3 of triangle-free subcubic cores of odd girth five therefore have the actual-girth bound.

## Two mass ledgers

As in the paid-seam proof, write x for the square root of a path's cheapest edge product. A three-edge path has private masses u,v with uv≥x² and its endpoint masses at least x²/u and x²/v. Give it credit for one third of each hub. The combined cost is at least

    u+v+(x²/3)(1/u+1/v) ≥ 8x/3.

Indeed if z=√(uv)≥x then this is at least 2z+2x²/(3z), increasing for z≥x. If only one endpoint is charged with share f, the cost is at least 2√(1+f)x by one-variable AM–GM. Longer paths have private mass at least 4x and can use that in every ledger below. The degree bound makes the one-third charges simultaneous without overlap.

If the four forced heaviest edges give no positive monochromatic closure, the expected bill ≤T²/32 and the two-hub ledger W≥8T/3 imply bill≤W²/225. Otherwise let P be the forced pentagon's total load. Its lifted cycle costs at least 3P in vertex mass. Outside it call V the sum of the loads on paths from the cycle to exterior hubs, and U the sum of all outside loads. No arc joins two pentagon hubs except the pentagon edges, by triangle-freeness. Charge no pentagon hub again.

* First ledger: give one third of each outside endpoint to every incident outside path. A link to the pentagon costs at least 4x/√3 and an outside–outside path costs at least 8x/3. Hence W≥3P+(4/√3)V+(8/3)(U−V).
* Second ledger: give each link one half of its exterior endpoint. An exterior vertex has at most two neighbors on the pentagon, since three would contain a neighboring pair and create a triangle. Thus this spends no mass twice. Each link costs at least √6 x and the other paths cost at least 2x even without hub shares. Hence W≥3P+√6 V+2(U−V).

Use the first when V/U≤33/40 and the second otherwise. Both imply W≥3(P+(79/100)U): at the chosen split their normalized outer coefficients are strictly above 79/100. The boundary case U=0 is immediate. The gain is that the first ledger is good for outside–outside edges, while the second is good for overlaps at cycle contacts; either alone can be too weak.

## The same paid-seam bills now fit

Retain the notation a≥1 and u≥0 of the paid-seam bound. It remains to check min(B1,B2)≤(4a+1+bu)²/25 for b=79/100, with

    B1 = 1 + (u²/4 if u≤2a; au/2 otherwise),
    B2 = [1+((4a−1)/3)²]/2 + (u²/8 if u≤2a; a(u−a)/2 otherwise).

For a≥3/2 use B1: concavity gives the u≤2a case at its two endpoints, and the unrestricted minimum of the difference for the other quadratic is ((32b−25)/(16b²))a²+a/(2b)−1, increasing and positive at 3/2. For 1≤a≤3/2, when u≤4/3 use B1≤1+u²/4 and the target at a=1; the two concave endpoints pass. If 4/3≤u≤2a, the difference against B2 is separately concave in a and u and is positive at all four corners of [1,3/2]×[4/3,3]. If u≥2a, its unrestricted u-minimum is [(32b−25)/(16b²)+1/2−8/9]a²+[1/(2b)+4/9]a−5/9, concave and positive at both endpoints. These are rational inequalities.

The proof needs the degree bound only for the specified fractional hub ledgers. Arbitrary-degree three-edge subdivisions with genuine square overlaps, and actual odd-girth denominators above the pentagon scale, remain separate.
