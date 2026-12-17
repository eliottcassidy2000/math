# The number of balanced menus under a bit budget

The [odd-divisor register](https://github.com/eliottcassidy2000/math/blob/2a95b71e3ecff3186d03eb65d8f71a3ef518f928/research/mondrian-prime-power-balanced-port-exact-menu-ideals.md) has driver drop (p^k), and setting (d) is integral exactly when (p^d+1) divides area/driver. The [complete dyadic menu](https://github.com/eliottcassidy2000/math/blob/b03f82f2d4d284c7d1877293298583fd1db0ea41/research/heraclitus_mondrian_dyadic_balanced_register_exact_menu_cost.md) has quadratic bit cost, but its calculation alone does not rule out exponentially many *sparse* cheaper menus. The [fixed-driver entropy](https://github.com/eliottcassidy2000/math/blob/341369fa2083e9c0afb70bb2e44ef375bc43d922/research/mondrian-balanced-port-menu-entropy-limit.md) leaves this budget question open.

**Result.** Among arithmetic menus with tile area at most (2^B), the number of different index sets is (2^{Theta(sqrt(B))}), even allowing the driver prime and exponent to vary. Each such menu has (O(sqrt(B))) possible settings, and the order is attained. The lower bound on menu count still holds for menus whose offered settings have no internal shape collision. This concerns a single arithmetic register, not simultaneous tiling or a circuit.

## Exact cost of any ideal

For an odd-divisor ideal (I), put (L_I=lcm_{d in I}(p^d+1)) and (P_I=prod_{d in I} Phi_{2d}(p)), with empty products equal to one. For (p=2), (L_I=P_I). For odd (p), the odd parts match. For the 2-part, form the list of (v_2(p^{2^j}+1)) over powers of two (2^j) in (I); the valuation of (L_I) is the largest item (zero for an empty list), while the valuation of (P_I) is their sum. Thus the ratio (P_I/L_I) is at most (2^{floor(log_2 k)}).

Indeed for an odd prime ℓ not dividing (p), an even order (2r) gives cyclotomic contributions at indices (2r) and (2rℓ^a) for (a>=1), with valuations (v_ℓ(p^r+1)) and 1 respectively, by lifting the exponent and Möbius inversion. In an ideal, the corresponding indices (rℓ^a) form an initial segment. Its last index realizes the entire valuation; any (d) that could contribute a larger valuation would force the corresponding (rℓ^a) into the ideal by odd divisibility. Odd orders contribute nothing. For odd (p), a term indexed by (d=2^j m) with (m) odd has the same 2-valuation as the term indexed by (2^j), and the even cyclotomic indices supporting 2 are powers of two only. Except at (d=1) each such cyclotomic valuation is 1. This proves the correction and the claimed bound.

The minimum integral area is (p^kL_I). Consequently the sum of weights (W(I)=sum_{d in I} phi(2d)) is (O(B)) whenever the area is at most (2^B), uniformly in (p). To see this, (log Phi_{2d}(p) >= c phi(2d) log p) with an absolute (c>0): for (p>=3), each root factor has modulus at least (p-1); for (p=2), the cyclotomic Möbius product gives (phi(2d)log 2+O(1)) uniformly, and the remaining bounded degrees have factors strictly larger than 1 in modulus, bounded away from 1 because primitive roots of bounded degree have bounded order (for instance phi(n) >= sqrt(n/2)). The 2-part discrepancy contributes (O(log k)) bits, absorbed since (k<=B).

## Count all cheap supports, not just ideals

Let (N(X)) count positive (d) with (φ(2d)<=X). Then (N(X)=O(X)), with an elementary proof. The average of ((d/φ(2d))^2) through (Y) is bounded uniformly: expand it as a sum over odd squarefree divisors with nonnegative multiplicative coefficients (g(ℓ)=(1-1/ℓ)^{-2}-1=O(1/ℓ)). The average is at most (prod_{ℓ>2}(1+g(ℓ)/ℓ)<infty). For (2^j X<d<=2^{j+1}X), the candidates have squared ratio at least (4^j), so their number is (O(2^{-j}X)). Sum the bounds and include (d<=X).

It follows that the sum of the cheapest (r) distinct weights is Ω((r^2)). For total menu count, even ignoring all ideal constraints, for (t>0)
```
# {index sets of weight <= W}
    <= exp(t W) prod_{d>=1}(1+exp(-t phi(2d)))
    <= exp(t W + C/t).
```
The last step uses `sum exp(-t phi(2d)) = integral_0^infty t exp(-tx) N(x) dx <= C/t`. Take (t=W^{-1/2}). Counting labels by index is intended, not counting the infinitely many choices of unrelated geometry. Even if the prime power driver is also recorded, for each prime (p) one gets the scale (sqrt(B/log_2 p)) for index sets, whereas recording the actual driver prime can trivially add exponentially many records (e.g. with the empty menu); that different quantity is not bounded here.

For the lower bound choose (p=2) and (k=c sqrt(B)) with sufficiently small fixed (c>0). The (k-floor(k/3)) top-band indices are independently selectable and all their closures have log-area (O(k^2)). The prime multiplier in the linked collision-free construction needs only (O(k)) extra bits, uniformly over all choices. The full menu on these drivers also gives the matching order of growth for the number of available settings.

## Where the translation helps

The [prime-run wheel atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/a84d3624adb0946ee86aa7ffe6fb61b3df3ae6d2/concepts/guarded-computation/capped-prime-runs-inverse-jacobsthal-dickson.md) separates local admissibility, global size, and real prime realization. The same separation prevents conflating programmable labels, common area, and geometric placement. The cyclotomic index chain keeps the exact prime-valuation certificates rather than treating different settings as paying for independent factors; after this accounting, the entropy bound follows solely from the distribution of index weights.

A direct BigInt comparison of lcm and cyclotomic products (with the 2-part correction) checked all 1,024 generator subsets of indices 1 through 10 at each of the bases 2, 3, 5, 7, 11, 16 (6,144 comparisons). The proof is uniform, not extrapolated from those tests.
