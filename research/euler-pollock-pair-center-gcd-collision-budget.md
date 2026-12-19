# The gcd sets the collision budget for two Pollock reflection centers

This extends the [split-center shell](./euler-pollock-nonzero-center-gap-separates-quadratic-heights.md) from fixed gap to macroscopic gaps, and is independent of the distinct [octahedral norm-menu problem](./pollock-octahedral-split-center-exact-norm-and-radius-budget.md).

Take positive integer centers u,v of comparable size H, and let 0≤a<u, 0≤b<v. The five-term height with fixed singleton differs by a constant from u a²+v b². Put g=gcd(u,v), m=u/g, n=v/g. The number of ordered off-diagonal collisions is at most
```
O(g H τ(m) τ(n) (1+log H)²),
```
where τ counts divisors and the implied constant depends only on the comparability factor. In particular almost every offset still gives a distinct height whenever g≤H^(1−δ), for any fixed δ>0. The statement allows u,v to be a fixed proportion apart and works on any positive parity subbox without additional losses.

Proof: write a collision as m(a′²−a²)=n(b²−b′²), and by symmetry take b>b′. Then there exists d|m such that b−b′=d s and b+b′=(m/d)t, with s,t positive. For example d=gcd(m,b−b′) works. For each fixed d the ranges are s≤H′/d and t≤2H′d/m where H′=max(u,v). Each possible s,t fixes b,b′ and leaves at most τ(nst) choices for a,a′. Bound τ(nst) by τ(n)τ(s)τ(t) and use Σ_{j≤Y} τ(j)≤Y(1+log Y) for Y≥1 (expand as a sum over divisors and use the harmonic bound). The product of the two range lengths is O(H²/m)=O(g H). Sum over d. This counts collisions, not distinct targets across different centers or different singleton values.

The gcd condition has real content: if u=v, the residual becomes a single Gaussian norm after removing its common factor, with far fewer distinct heights. Mere physical separation is also insufficient, e.g. u=2v leaves the fixed binary norm 2a²+b² after scaling. The relevant design criterion is the size of the reduced center pair, rather than gap alone. This is partial progress, not a proof of Pollock.