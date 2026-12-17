# Exact high-increment sieve for the e=1 quota endpoint

The [two physical primorial fences](https://github.com/eliottcassidy2000/math/blob/a79ba1dadc721f263d6d26850927df7559348356/research/gilbreath-one-extra-quota-physical-two-primorial-fences.md) leave a short unresolved band of primes above the longer fence. In the e=1 branch, all those local counts are explicit.

Write Q≥4 for the dyadic balancing size, m for the odd quota parameter (3≤m<Q), n=Q²+mQ+1, and P=n−Q. In this branch the physical gaps are one low half-gap a, then P−1 high half-gaps a+b, then Q low half-gaps. Denote S=a+b. Fix a to be the odd primorial through Q+1. Admissibility forces S to be divisible by the odd primorial through P, and for all primes up to P this condition also suffices: above Q+1 the repeated high progression collapses, while the Q+1 final progression points plus the initial point total at most Q+2, below the next possible odd prime. Below the low fence both a and S vanish. Parity and all primes above n+1 are automatic.

For p=P+d prime with 1≤d≤Q+1, the exact number F_p of forbidden S residues modulo p is
```
F_p=Q                         if d=1,
F_p=floor(Q/2)+1              if d=2,
F_p=floor(Q/d)+1_(d=Q+1)      if d≥3.
```
Consequently, among the positive multiples S of the upper primorial (discard the finitely many S≤a), the admissible fraction is exactly the product of (1−F_p/p) over this middle band. The distinct +1 at d=2 comes from the exceptional first low gap, not from another point in the repeated train.

## Proof

S=0 modulo p always passes as above. Otherwise normalize by 2S and translate the last repeated endpoint to zero. The P repeated endpoints cover the interval [−(P−1),0]; the missing residues are [1,d]. The trailing points are jr, 1≤j≤Q, with r=a/S, and the exceptional first position is d+1−r modulo p. Set s=S/a=r^-1. A hole y is covered by the tail exactly when ys belongs to [1,Q] modulo p.

If s belongs to [1,Q], all ys for 1≤y≤d are below p: indeed dQ≤Q(Q+1)<P. So the tail covers every hole iff s≤floor(Q/d). Otherwise it can leave just one hole only at y=d, which is filled by the exceptional point iff r=1. That contributes s=1 when d=Q+1, and no other extra case.

If s does not belong to [1,Q], hole 1 must be filled by the exceptional point, forcing r=d. Since dQ<p, the tail points jd can belong to [1,d] only at j=1, covering y=d. This fills all holes only when d=2 (d=1 already forces s=1 and belongs to the previous case). The case gives one extra forbidden class, completing the count. The product formula then follows from CRT with no assumptions on prime-tuple frequencies.
