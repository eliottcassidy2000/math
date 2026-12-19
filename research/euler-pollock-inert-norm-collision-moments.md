# Inert norm primes also give linear Pollock collision moments

This complements the [ramified prime 3 calculation](gauss-pollock-ramified-norm-collision-moments.md). Fix an odd prime p≡2 (mod 3). Let h,a,x,y be uniform mod p^k, put N=x²+3y², and observe the shared-index discrepancy

    V = a[N−(19a²−8ha+h²)].

As before this is (T−(h³−h)/6)/4 after an invertible target-coordinate change. Write D_k for the joint density of (h,V) relative to uniform mod p^k. For r≥1,

    sup_k ||D_k||_r ≍_p r.

The norm-density formula at precision k is exact. At a nonzero value of odd valuation it is zero. At an even valuation 2t<k it is 1+1/p, independent of the unit, and at zero it is p^(k−2 ceil(k/2)), namely 1 for even k and 1/p for odd k. Indeed −3 is a nonsquare, so v_p(N) is twice the common minimum valuation of x,y. A unit norm has p+1 preimages mod p in the quadratic extension; every one is nonsingular, contributing p^(k−1) lifts to each target unit at depth k. Peeling t powers from both coordinates costs probability p^(−2t) and gains the reciprocal scaling in the density. The zero event asks for both coordinates to be divisible by p^ceil(k/2).

For fixed center valuation t, the translated and scaled norm has L^r norm at most (1+1/p)p^(t(1−1/r)), including a=0 with t=k. Averaging over centers gives O_p(r) by a geometric sum. Conversely if h,v are both divisible by p^m and 3t<m, the forced norm 19a²−8ha+h²+v/a has valuation 2t. The coefficient 19 is a unit at every inert p. So the norm density on this entire preimage remains 1+1/p and each center stratum contributes the same positive order-one amount to the discrepancy density. Thus D_k(h,v)≫_p m throughout a box of measure p^(−2m) for k≥m. Taking m of order r proves the lower estimate.

In particular the depth-uniform upper tail under uniform target coordinates is at most C_p exp(−c_p u) at density level u, by using moments of order proportional to u. For some sufficiently deep precision the lower bound is exp(−O_p(u)), by the explicit box above. This contrasts with the split norm: at inert primes there is no additional moment growth from cancellation between norm terms. The statements concern congruence probabilities, not integer-height coverage.
