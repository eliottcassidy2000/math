# Five Hasse marks require at least 887 digits at moment 12,068,817

The [496-digit four-mark witness](https://github.com/eliottcassidy2000/math/blob/1a7838051810b4d823b07dfc654159dd9b56ae9e/research/principia-four-hasse-marks-exact-length-496.md) leaves the next length question open. For five marks the [all-order moment law](https://github.com/eliottcassidy2000/math/blob/b9b8e23a4b9c5b5058ffd1ffcde828ba87657307/research/principia-all-hasse-marks-exact-resonance.md) gives q=12,068,817 and digit cap D=24,137,634. I exclude length 886 and all shorter lengths. This does not establish existence at 887.

Use the reverse-ordered carries y_0=b, y_L=0 and digits e_j=81y_j−64y_(j+1). At the critical moment, 17^5 divides b and |b|≤floor(D/17)<2·17^5, so take b=1,419,857 by sign reversal. Pad at the zero end to length 886. Put w_j=(64/81)^j/81. Subtract the degree-four interpolant of w on the exact index set (59,221,443,664,826). The residual R_j still sums against e_j to b because all five Hasse marks vanish. For j<59, retain the integer lower envelope as in the four-mark exclusion: each interior carry coefficient 81R_j−64R_(j−1) is nonpositive, as is the closing coefficient −64R_58. The independent box bound on the rest gives U−b between −0.016356 and −0.016355. These interval endpoints, the signs and the bound are verified by rational arithmetic below.

```python
from fractions import Fraction as F
from math import prod
L,b,D=886,17**5,17**6+65
V=(59,221,443,664,826)
w=[F(64,81)**j/81 for j in range(L)]
R=[w[j]-sum(w[k]*prod(F(j-t,k-t) for t in V if t!=k)
            for k in V) for j in range(L)]
assert R[58]>0 and all(81*R[j]<=64*R[j-1] for j in range(1,59))
g,U=b,0
for j in range(59):
    h=max(-(D//17),-((D-81*g)//64))
    U+=R[j]*(81*g-64*h)
    g=h
U+=D*sum(map(abs,R[59:]))
assert F(-16356,10**6)<U-b<F(-16355,10**6)
```

This carries the interpolation strategy to one additional marked order. The [ramified-center atlas](https://github.com/eliottcassidy2000/math/blob/main/05-knowledge/results/micro_macro_descent_atlas_20261205/FIXED-POINT-THREE-CYCLE-GOLDEN-TORSION.md) motivates checking real response and integral admissibility separately. The [27-address odometer](https://github.com/eliottcassidy2000/math/blob/main/05-knowledge/results/twin_sandwich_27_projective_odometer_20261206/README.md) motivates keeping the named higher-power boundary, here the factor 17^5; replacing it by any nonzero carry would not prove the exclusion. The [8–9 Ferrers fork](https://github.com/eliottcassidy2000/math/blob/main/05-knowledge/results/squaresum_ferrers_routed_zeckendorf_fork_20261209.md) suggests using the integer read on just the costly prefix, where the residual changes slowly enough to certify every carry coefficient’s sign. This is an unrestricted carry result, not a pinned-phase or Collatz theorem.
