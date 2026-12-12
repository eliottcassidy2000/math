# The overlap between two hidden trace clocks is itself a field clock

Follow [the count of all cyclic readers](./hadamard_trace_clock_all_regular_cyclic_readers_20261212.md). Each reader is the multiplicative group of a field algebra E⊂End_(F_q)(V), with |E|=q^n. Fix one copy E. For any other copy E', their common transports are exactly the nonzero elements of the common subfield E∩E'. Thus the possible overlap orders are q^f−1 with f|n, and the exact count at each f is given by divisor inversion.

Let E_f be the unique subfield of E of size q^f. The number N_f of readers containing E_f is
```
N_f = |GL_(n/f)(q^f)| / ((n/f)(q^n−1)).
```
Indeed those readers are fields acting on V compatibly with its existing E_f-module structure. Any two such field structures are conjugate by an E_f-linear map: identify each field with F_(q^n) over E_f and the space with its one-dimensional module over that field. Inside GL_(n/f)(q^f), the normalizer of its multiplicative group is the group of its nonzero multiplications and its n/f Frobenius powers over E_f. That gives the quotient above.

Membership of E_f in a second reader depends only on f dividing the degree of E∩E'. Consequently the number with exact intersection F_(q^f), including the original clock if f=n, is
```
Σ_(f|g|n) μ(g/f) · |GL_(n/g)(q^g)| / ((n/g)(q^n−1)).
```
This records the hidden relation that merely knowing the number of clocks loses. In prime dimension every two distinct clocks share exactly the base-field scalar group. In the unmarked Bose–Chowla 80-clock, all 36 possible clocks therefore agree pairwise on the same scalar group of order eight, and on no additional transport. In dimension four over F_3 there are 75,816 clocks, of which 35 other clocks share the F_9 scalar transport of order eight with a fixed reader; the other 75,780 share only the F_3 scalars of order two.

The graph supplies the ambient vector-space axes, but comparing two full cyclic readings identifies a smaller subfield independently of either choice of generator.
