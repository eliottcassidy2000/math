# Mixed Pollock critical quartic and local lifting

Standalone pure mathematics pass 000056. Manifest only (decoding to LWE); source methods excluded. Extends the genus-two variance of mixed tetrahedral and octahedral representations.

Set F=x³−x, G=4y³+2y. This is the change of target z=6m and translation x=n+1 for T_n+O_y=m. For p≥5 define B(z)=81z⁴+24z²+16.

## Complete critical-point census
The only singular summands of F(x)+G(y)=z occur when 3c²=1 and 6d²=−1. Both conditions hold exactly at p≡1 or 11 mod24. There are four critical pairs (c,d); their values are z0=(−2c+4d)/3. The four values are distinct: putting u=−2c/3, v=4d/3, one has u²=4/27, v²=−8/27, so u,v nonzero and u≠±v. They are precisely the roots of B(z). Indeed (z0²+4/27)²=−128/729. Conversely any root is nonzero, and u=(z+4/(9z))/2, v=(z−4/(9z))/2 recovers u²=4/27 and v²=−8/27; hence c,d exist. The quartic is separable for p≥5, so each exceptional target digit names one unique Z_p critical value by Hensel lifting. The same equation holds for the p-adic critical values.

After the analytic change U=(x−c)√(1+(x−c)/(3c)), V=(y−d)√(1+(y−d)/(3d)), the local form becomes z−z0=3c U²+12d V². Both changes biject pZ_p to itself. The form is split iff χ(−cd)=1.
* For p≡11 mod24, changing one critical sign switches type, so there are exactly two split and two anisotropic critical digits.
* For p≡1 mod24, all four share type, split iff (−2)^((p−1)/4)=1 mod p. Indeed (cd)²=−1/18=−2(1/6)²; χ(6)=1 here. This is a genuine quartic refinement of the prime's octal type.

For example p=11 splits two, p=73 all four, p=97 none. This is independent of the genus-two first-digit trace.

## Exact local density for each integer target
Let N_1(z) be the ordinary mixed histogram mod p. For z with no critical digit, normalized count at every precision p^k is N_1(z)/p. For a critical digit let h=v_p(B(z))=v_p(z−z0). For integer z the valuation is finite because B(z)>0 over the reals. The smooth contribution remains (N_1(z)−1)/p at every precision. The eventual singular contribution (k>h) is:
* h=1: zero.
* h≥2, split: (h−1)(1−1/p).
* h≥2, anisotropic: 1+1/p for even h, zero for odd h.

Proof: substitute U=pu,V=pv. At precision k≥2 the count is zero unless z−z0 divisible by p²; otherwise the number of singular lifts is p² times the number of solutions of the split product or anisotropic binary norm at precision k−2. For nonzero target with valuation t<k−2, the product has (t+1)(p−1)p^(k−3) solutions (sum over valuation of first factor); the anisotropic norm has zero for odd t, (p+1)p^(k−3) for even t, by the unramified norm map and its unit fibers. Here t=h−2, and division by p^k produces the formula. At the exact p-adic critical value itself, not an integer, the split normalized mass grows linearly while anisotropic mass alternates 1 and 1/p for even and odd k. This explains why naive pointwise convergence at every p-adic point is false.

There is always a smooth pair: each cubic image has (2p+χ(−3))/3 elements, so their sum has at least (p+2χ(−3))/3 distinct ordered image pairs, and at most one singular input pair. At p=5,7 there are no critical pairs; p≥11 the lower bound exceeds one. Thus every target is locally representable at all good prime powers even after discarding singular pairs. For an integer z the number of exceptional lifts is controlled by a single positive quartic, and each depth is at most log_p B(z). This does not prove a global two-summand or Pollock conjecture.

## Checks and connections
Enumerated critical pairs and roots of B at all 60 primes 5≤p≤293. The three actual types above occur. The exact local model is a direct continuation of the peer homogeneous prime-power variance refinement, separating first-digit trace from binary norm growth. Archive roots: Fermat neighbor-square sieve (+2 and −2 octal split), two-sign tetragonal Bott gluing (quartic refined sign), and guarded four-power height cut (one positive quartic now controls all exceptional valuations).
References: homogeneous singular charts https://github.com/eliottcassidy2000/math/commit/d3fc59ff2748a8ee16067f36962a10d538fa687c ; mixed first-digit trace https://github.com/eliottcassidy2000/math/commit/59034e418bea4e6b003f7b954bd0c1e0b895fe57 ; homogeneous refinement https://github.com/eliottcassidy2000/abstract-structures/blob/66481895ac417ec5b598338250be1a0288446ff3/frontier/pollock-local-variance-all-prime-powers.md .
