# A star can hit the second support tier, but the graph alone does not decide

2026-12-10. Uses the [second-tier tensor classification and finite trace test](grh_second_support_gap_conductor_conflict_graph_20261210.md). This concerns certificates against arbitrary nonnegative shared-zero multiplicities, not actual zero overlap.

**Theorem.** A conflict star whose leaf kernel orders are all odd has optimum \(3\cdot2^{d-1}\). One symmetric center and one-sided leaves suffice, regardless of the center's order. But the same star graph with even leaf orders can skip that tier: \(q=455=5\cdot7\cdot13\), whose final orders are \(4,6,12\), needs at least 14 taps. For contrast \(q=6975=9\cdot25\cdot31\), orders \(3,5,30\), has the same two-edge star and exactly 12 taps.

## Odd leaves

Isolated axes factor out by coprime cyclotomic trace. Let the center root be \(z\ne1\) and the leaf roots be \(v_i\ne1\). Normalize Galois traces by degree. The leaf orders are odd and pairwise coprime; partition the prime-power parts of the center root among the prime sets of the leaf orders, plus a disjoint residual, writing \(z=u_0\prod_i u_i\). An overlapping part \(u_i\) lies in the odd-order cyclotomic field for its own prime block (possibly at higher powers than the leaf itself), and different blocks are linearly disjoint.

Put \(B_i=\tau(1-v_i)>0\) and \(C_i^\pm=\tau(u_i^{\pm1}(1-v_i))\) in each block. For nontrivial odd-order roots \(v\), the normalized trace lies in \([-1/2,1/8]\), by \(\tau(v)=\mu(\operatorname{ord}v)/\varphi(\operatorname{ord}v)\). If neither \(u\) nor \(uv\) equals 1, the difference of the two traces has magnitude at most \(5/8\), strictly below \(B=1-\tau(v)\ge7/8\). If one equals 1, the difference is exactly \(B\) or \(-B\). Thus \(|C_i^\pm|\le B_i\), and if \(u_i\ne1\) at least one sign has strict inequality: both \(u_i\) and its inverse cannot equal \(v_i^{-1}\) in an odd-order group unless \(v_i=1\).

The proposed multiplier \((2-z-z^{-1})\prod_i(1-v_i)\) has normalized trace
\[
 2\prod_iB_i-\tau(u_0)\prod_iC_i^+-\tau(u_0^{-1})\prod_iC_i^-.
\]
If some \(u_i\ne1\) the two subtracted magnitudes have sum strictly below \(2\prod B_i\). Otherwise this is \(2(1-\tau(u_0))\prod B_i>0\), because \(u_0=z\ne1\) and trace is real. This proves protection and uses \(3\cdot2^{d-1}\) taps, the first possible support above the unprotected cube.

## Exact finite failure at 455

The only candidate at 12 taps has a three-tap factor on the center of order 12; the leaves have orders 6 and 4. Set the center locations to \(0,a,b\in\mathbf Z/12\) with \(1\le a<b<12\), and the center factor to \(1-u z^a-(1-u)z^b\). By the Galois trace criterion, for every \(z=\zeta_{12}^i\ne1\), \(v=\zeta_6^j\ne1\), \(w=\zeta_4^k\ne1\), the trace of the product with \((1-v)(1-w)\) must be strictly positive. The following exact rational verifier tests the resulting open interval for \(u\) for **all 55 location pairs**. It uses the integer trace table of \(\zeta_{12}^t\), so floating-point borderline decisions are absent.

~~~python
from fractions import Fraction
from math import gcd

# Ramanujan trace c_12(t), exact in Q(zeta_12).
by_order = {1: 4, 2: -4, 3: -2, 4: 0, 6: 2, 12: 0}
tr = [by_order[12 // gcd(12, t)] for t in range(12)]
rows = []
for i in range(1, 12):
    for j in range(1, 6):
        for k in range(1, 4):
            h, l = 2*j, 3*k
            rows.append([
                tr[i*d % 12] - tr[(i*d+h) % 12]
                - tr[(i*d+l) % 12] + tr[(i*d+h+l) % 12]
                for d in range(12)
            ])

def feasible(a,b):
    lo = hi = None
    for T in rows:
        N, D = T[0] - T[b], T[a] - T[b]  # N - D*u > 0
        if D == 0:
            if N <= 0: return False
        elif D > 0:
            x = Fraction(N,D)
            hi = x if hi is None else min(hi,x)
        else:
            x = Fraction(N,D)
            lo = x if lo is None else max(lo,x)
        if lo is not None and hi is not None and lo >= hi: return False
    return True

assert len(rows) == 165
assert not any(feasible(a,b) for a in range(1,12) for b in range(a+1,12))
~~~

The next possible support is 14 by the slice gap. This establishes two actual conductors with isomorphic conflict stars but different support behavior. It does not determine the exact optimum at \(455\) above the excluded tier.
