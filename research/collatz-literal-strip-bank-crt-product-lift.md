# A literal strip bank can be turned into actual products by one shared CRT lift

The [Petersen strip exclusion through 32 wraps](https://github.com/eliottcassidy2000/math/blob/a9ba8957ee08017ea4ec5b79aad9880b48dec6c1/research/collatz-petersen-third-strip-exclusion-through-32.md) deliberately searches for live supports of *real-valued* product coordinates. The following shows when an eventual surviving strip template can be implemented by honest multiplication-table cells. It applies equally to pairs and to the [three-strip orientation template](https://github.com/eliottcassidy2000/math/blob/db23b5a4b783073ff5a85863a3a7bb05a31d55b8/research/petersen-three-triple-checks-preserve-distance-and-orient.md). It does not supply such a template.

Suppose k desired supports in a fixed finite rail template are each witnessed, for all sufficiently large parameters M in one arithmetic progression, by an interval
```
P in [theta_e M + a_e, theta_e M + b_e),  e=1,...,k,
```
after removal of any forbidden third strip. All slopes are positive rationals, all offsets are fixed, and only a fixed finite range of wrap counts is used. Require that each interval contains an admissible integer on a common subprogression. In particular width greater than one suffices. Any upper wrap-cap restriction must already be satisfied by these witness intervals (or imposed by shrinking them before this test).

**Claim.** There are infinitely many common orders M for which every support has a literal product witness. For k>=2, the witnesses fit a common square of radius O(M^(1−1/k)). At any fixed relative aperture eta>0 the construction gives infinitely many choices at radius at most eta M. The implicit constant can depend on the template.

**Proof.** Refine the order progression to M=M_0+L s, with L divisible by the slope denominators and by the original order period. For each support choose an admissible integer offset at the progression's base; as s changes, it gives an integer product candidate
```
P_e = A_e s+B_e,
```
where A_e=theta_e L>0 is integral. Fix k pairwise coprime trial factors of comparable size T, all coprime to the respective A_e. An explicit choice is t_e=D(T+e)+1 for e=1,...,k, where D is a common multiple of the A_e and of all positive differences of indices. A common prime factor of t_e,t_f would divide D(f−e) and hence D, which is impossible. Also gcd(t_e,A_e)=1. Thus the conditions t_e | P_e are independent linear congruences in the same s. CRT supplies one class modulo N=product t_e. Choose its representative in [N,2N), so M has order T^k and all products have order M. The cell for e is
```
(t_e, P_e/t_e).
```
Both indices are positive integers, of sizes O(T) and O(M/T). For k>=2 the larger is O(M^(1−1/k)), which is smaller than every table order for sufficiently large T because each order is a fixed positive multiple of M plus a bounded offset. The chosen product sits in the same strip interval and has the advertised support. The k=1 argument for fixed relative aperture instead holds the first factor constant and sufficiently large, and lets s grow within the single CRT class.

If each surviving strip is narrower than one, the stated integer prerequisite must first be tested by refining the common order parameter to fix the fractional parts of theta_e M. The proof cannot introduce a missing integer witness, nor can it make incompatible supports coincide. It also does not assert a square-root optimal aperture: the CRT product is paid for jointly rather than by claiming k separate small factors at a predetermined M.

So once an integer strip template exists, nonavailability of products at the square-root crop and nonexistence of a physical table realization at every aperture are distinct obstructions. The construction converts the template into physical cells while keeping the same table correspondence throughout.
