# The positive Collatz orbit quotient is indiscrete, even with phase marks

This uses the shortcut T(x)=(3x+1)/2 for odd x and x/2 for even x. Give the positive integers the topology induced from the 2-adic integers. Compare [Bernstein–Lagarias on the parity conjugacy](https://www.cambridge.org/core/services/aop-cambridge-core/content/view/6975BB4A8C46CF6842217043AAF9EC13/S0008414X0004606Xa.pdf/div-class-title-the-3-span-class-italic-x-1-conjugacy-map-div.pdf). The conclusion below concerns the positive integers themselves, not merely a dense set of 2-adic starting points.

## Exact reverse witnesses in any cylinder

Fix a length-L prefix w with o odd steps. It prescribes exactly one residue class modulo 2^L: induction uses the invertibility of 3 modulo powers of 2. Its affine formula is 2^L T^L(x)=3^o x+C_w. Fix any positive target y prime to 3 and put

    x_e = (2^(L+e) y - C_w)/3^o.

If o>0, C_w is a unit mod 3: only the summand from the last odd step survives, and it is a power of 2. Powers of 2 run through all units mod 3^o, with exact period 2·3^(o−1) (reduce mod 3 and use v_3(4^k−1)=1+v_3(k)). Hence exactly one exponent class makes x_e integral. For all sufficiently large exponents in it, x_e is positive, lies in the prescribed class (reduce the affine equation mod 2^L and use oddness of 3), and hits y after L+e steps. For o=0 all exponents work. This produces infinitely many witnesses, with an exact logarithmic density for this explicit family, not a count of all reverse witnesses.

Every positive orbit reaches a state prime to 3: an even multiple of 3 can only halve finitely often before it is odd, and the next odd step leaves the multiples of 3. Thus every weak orbit component is dense, whether or not there is more than one. Any nonempty open union of components is the whole space. The quotient by eventual intersection is therefore indiscrete. Any continuous component label into a Hausdorff space is constant. None of this says how many components exist.

## Phase does not repair the quotient

Even the two synchronized classes of the known 1↔2 component are separately dense. For a word containing an odd step at last index j (zero-based), C_w≡2^j (mod 3). With y=1, the required L+e has parity j. Given any cylinder, extend its prefix to make the last odd index even or odd as desired, then apply the witness formula. Therefore both possible parities of the hitting time at 1 occur in every cylinder. No continuous label on this basin can detect that phase in a discrete two-point target.

The sample pairs show why the times deserve explicit marks. The pairs (3,4), (10,11), and (31,32) first share 4, 10, and 8 respectively, with shortcut times (3,0), (0,5), and (64,2). Thus their phase differences are odd, odd, and even. Knowing that they meet, or even that they end on the same cycle, forgets the difference. Knowing only the phase then forgets where the meeting happened.

## What to demand of a geometric model

In a tournament intended to encode components, orient between components and permit internal strong components. The resulting condensation is linearly ordered because every pair of vertices has an arc, and a directed triangle of components would collapse them. But any such ordering read out as a continuous orbit-invariant Hausdorff label on the 2-adic positive integers collapses. This is the precise information loss, analogous to keeping intrinsic topology while forgetting the ambient complement in the horned-sphere discussion. It is not a construction of an exotic smooth structure. A useful smooth realization has to carry noninvariant marks (for example first-hit clocks and branch addresses) or a topology incorporating real height; simply smoothing a quotient that forgot these marks cannot recover them.
