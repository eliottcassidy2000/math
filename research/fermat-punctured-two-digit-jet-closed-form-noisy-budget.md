# The exact fixed-bank budget for all two-digit merged jets

Take p+r independent unit-clock registers in one merged residue class, 1≤r≤p, and a common reply precision above the largest consecutive-bank Smith exponent. Let d≥1 be the desired whole-report Hamming distance (for f arbitrary wrong reports and u erasures, use d=2f+u+1). Using the [exact punctured distance](fermat-punctured-two-digit-jet-exact-distance.md), the minimum number of fixed reports, with repetition allowed, is
```
d=1:                       p+r
d≥2, r=p:                  p·ceil(p d/(p−1))
d≥2, p odd, r<p:           p d
d≥2, p=2, r=1:             2d + (d mod 2).
```
In particular the partial second digit has no extra cost over the unavoidable low-digit rows once any redundancy is requested at an odd prime. The penalty at full second digit is genuine: at p=3, d=3, five merged clocks require nine reports but six clocks require fifteen.

## Proof and explicit banks

Let n_u be the number of reports in low-digit row u, and b_u=n_u−max_v w_uv, with w_uv the high-digit multiplicities. The source distance formula is the smaller of min n_u and the sum of the c=p−r+1 least b_u. With row totals fixed, balance the p high digits, giving b_u=floor((p−1)n_u/p). This simultaneous balancing never decreases distance.

For d=1, every row must be populated. At most c−1 rows may have b_u=0. Thus at least r rows require a second report in a different high digit, and that choice attains distance one in exactly p+r reads. For r=p, c=1 and each row needs both n_u≥d and b_u≥d. The latter requires exactly ceil(pd/(p−1)) per row, with balanced placement.

For any odd p and r<p, the row lower bound is pd. Put d reports in each row. Then c≥2 and floor((p−1)d/p)≥floor(2d/3)≥ceil(d/2) for all integer d≥2: for d=2k this uses 4k/3≥k, and for d=2k+1 with k≥1 it uses (4k+2)/3≥k+1. The c cheapest rows therefore suffice at the lower bound, even with erasures and errors together when d is chosen as above.

For p=2,r=1 the constraint is floor(n_0/2)+floor(n_1/2)≥d as well as n_u≥d. With both n_u=d it fails by one exactly when d is odd; adding a single report to either row fixes it. In particular d=3 costs seven as in the [binary parity-control example](fermat-delay-weighted-lucas-distance-and-exact-budget.md).

This optimizes the fixed-bank model with independent registers at a prescribed precision. It neither gives an adaptive lower bound nor applies the independent-register obstruction to a shared nonlinear parent.
