# Exact two-scale recovery of a tripartite book width

2026-12-12. [Hadamard's fixed-density tripartite note](https://github.com/eliottcassidy2000/math/commit/ce6a914cca89fc73cb85d13e7d94fab54c90e2b2) shows that at fixed order n and size m above Mantel, the largest part B lies between n/3+d and n/3+2d, with d=√(n²−3m)/3. Triangle counts recover B, and uniformly the error exponent is at least 1/3. The exact modulus distinguishes the fixed-density and balanced limits.

Let B≥B′ be book widths in two weighted complete tripartite graphs with the same n,m and triangle totals T,T′. Set r=B−B′. Then
```
T−T′ ≥ r²(3d+r).
```
The estimate is sharp at every r∈[0,d]: start the smaller book at B′=n/3+d and take the larger at B=n/3+d+r. Thus the exact worst recovery error under a triangle-count discrepancy budget E is the smaller of d and the positive solution of r²(3d+r)=E (zero at E=0). The familiar upper bounds r≤E^(1/3) and r≤√(E/(3d)) are two expressions of the same exact formula; at fixed d>0, the latter has the sharp exponent 1/2.

Indeed put u=B−n/3 and v=B′−n/3. The degree-score read is constant at 2n, while Vieta gives a triangle count u³−3d²u plus a constant independent of u. Subtracting and taking u=v+r yields
```
T−T′ = r³+3vr²+3(v²−d²)r.
```
This is increasing in v≥d, so the smallest discrepancy for a given r is at v=d. Every v in [d,2d] is attainable: the other centered values have sum −v and squared sum 6d²−v², and their maximum is at most v precisely because v≥d. Above Mantel we have d<n/6, so their uncentered values are positive.

For rational exact witnesses near r=0, take rational n,d with 0<d<n/6. Parametrize the centered triples as d(−2a,a+b,a−b), where a=(3−s²)/(3+s²), b=6s/(3+s²), and s ranges over small positive rationals. Then a²+b²/3=1 and the largest centered part is d(a+b) with r=d(a+b−1)>0 tending to zero. This gives equality in the modulus against the reference triple d(−2,1,1). Rational scaling realizes the two triples as actual integer part sizes at a common order and edge count; equivalently the sharpness is seen in normalized densities. The cubic-root exponent remains sharp if d may shrink, as in Hadamard's endpoint family.

Nothing here assumes that general graphs with the same (n,m,T) have the same book width, or addresses the fixed-cap limits of Erdős #600.
