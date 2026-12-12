# Perfect marked cubes force the same coordinate order at every prime

This is a finite integral height test for the absolute-shtuka direction, not a construction of an absolute shtuka. In the [marked Kummer height model](https://github.com/eliottcassidy2000/math/commit/54f73f034e6c0d91a0055a3a3805be73ed09a52a), the local Smith data can agree while section heights differ. At the exact cube-volume bound, there is a complete criterion: all primes must choose the **same** order of the marked coordinates.

Let the odd radix be b≥3, N=b^r, R=(b−1)/2, and a=(a_0,…,a_(r−1)) be the marked coefficients of x↦Σa_i x_i mod N. Ask whether the box [−R,R]^r supplies an integral section in every fiber. It has exactly N sites, so coverage means a bijection. The necessary and sufficient condition is
```
       gcd(a_j,N) = b^π(j)    for a single permutation π of 0,…,r−1.
```
Equivalently, if p^e exactly divides b, the exact local orders v_p(a_j)=eπ_p(j) must be the same slot permutation π_p for every p. A zero coefficient cannot occur in a successful bank.

## Fourier proof with a literal order test

At a nontrivial character χ of Z/N of order d, the Fourier transform of the fiber-count function factors as
```
                Π_j Σ_(x=−R)^R χ(a_j x).
```
The j-th geometric sum vanishes exactly when χ(a_j) is a nontrivial b-th root of unity. For d=p^k this means v_p(a_j)<k≤v_p(a_j)+e. The r intervals of length e must cover all er values of k; equality of the total lengths forces them to partition that range, so the local valuations are exactly 0,e,…,(r−1)e.

For a mixed order d, let k_p=v_p(d) on its nonempty prime support and t_p=floor((k_p−1)/e_p). A slot kills that character iff its local levels satisfy
```
        π_p(j) ≥ t_p for all selected primes, with equality for at least one.
```
Choose t_p=r−1 at every prime of b: there must be one common last slot. Then choose t_p=r−2 at every prime: the common last slot cannot work, since there is no equality, so there must be one common penultimate slot. Continue downwards to force the entire common permutation. Conversely with a common permutation, the slot at level max_p t_p kills the character. Thus the unobserved mixed character is exactly the obstruction to combining local cube sections; comparing Smith tuples alone cannot read it.

For b=3 and r=3, the 27 points are genuine marked ternary digits. Valuation levels 0,1,2 recover the whole 27-clock without a wrap collision. For several primes, the mark that couples those valuation levels is indispensable.

## A broken 225-site cube hits exactly 105 classes

For distinct odd primes p,q, set b=pq, r=2 and consider the crossed coefficients (q,p). Locally modulo p² and modulo q² this is an optimal digit chart: both see levels 0 and 1, but in opposite order. It has the same local Smith tuple at both primes as the aligned coefficients (1,pq). Yet in the volume-bound cube its reachable residue count is exactly
```
                b² − (b−p)(b−q) = b(p+q−1).
```
Indeed absolute differences of values are at most (b−1)(p+q)<b², so equality modulo b² means equality as integers. Two integer pairs have the same value iff their difference is a multiple of (p,−q). Each fiber is one chain in that direction; exactly (b−p)(b−q) points have a predecessor still in the box, proving the count.

More generally the **precise section radius** of the crossed chart is the smallest integer L satisfying
```
    floor((2L+1)/p) + floor((2L+1)/q) ≥ pq+1.
```
To see this, fix the two residues modulo p and q of the desired output. They force x mod p and y mod q separately. Write x=x₀+p u,y=y₀+q v, so the remaining residue coordinate modulo pq depends on u+v. Each variable runs through a consecutive interval, and all residues occur iff their combined interval has at least pq points. The smallest sizes of the two intervals are the two floors above, and their worst residues occur independently. This proves both necessity and sufficiency, not merely a diameter lower bound.

In particular p=3,q=5 gives N=225. The aligned map has exact radius **7**; the crossed one hits only **105** of the 225 classes at radius 7 and needs radius **15** for all classes. All one-prime projections are uniform at radius 7, while one mixed marked test detects the failure. The ratio of the two required radii can be unbounded as the two primes grow. This 225→105 count describes an integral section geometry, not the red palette on the 81-vertex board.
