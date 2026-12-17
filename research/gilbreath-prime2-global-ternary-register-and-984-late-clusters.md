# All ternary packets on a route share one two-bit register

The [shared-carry rank-six lemma](https://github.com/eliottcassidy2000/math/blob/c656547f845c3d4a289b1b3b4849fb519bb5e091/research/gilbreath-prime2-sharp-six-rank-ternary-packet-carry-cancellation.md) pays two remainder directions per alternating cluster. That payment is **global**, not per cluster. This improves the necessary count in the same calibrated terminal collar from 656 to **984 distinct free odd clusters strictly after depth 16,777,215**. It does not exclude all such arrangements on the prime tape.

## The common residue coordinate

Use the ternary denominator Q(z)=1+z+z² and V=F₂[z]/Q=F₄. In the rank-six proof every unreflected coefficient A_D(x+c) splits, on one P-wide physical rectangle, into:
- a main term obtained by applying a row-dependent F₂-linear functional of V to g(v)=(1+z)^v, independent of the carry;
- at most two rank-one endpoint terms.

The coefficient number D, shift c, high-row index and cutoff affect the functional, not g. A reflected coefficient uses the column P−1−v instead. But
```
g(P−1−v)=(1+z)^(P−1) g(v)^(-1)=(1+z)^(P−1) g(v)^2.
```
The second equality holds because every g(v) lies in F₄*. Frobenius squaring and multiplication by the fixed unit are F₂-linear: **reflection also uses the same two coordinate functions of g(v)**. Thus arbitrary many clusters, in both orientations and with different endpoints, contribute at most two remainder directions in total. Only their endpoint terms need separate accounting. This remains true after the high-address projection.

## Late terminal application

After the stated depth cut there is still ≥6,144 actual rank in the terminal rectangle. With loss L≤735, the exterior odd-run terms and costly corners account for at most 3L+4, as in the previous packet bound. For C free alternating clusters the signed two-endpoint formulas require at most 4C exceptional rank, plus the globally shared 2. Consequently
```
6144 ≤ (3·735+4) + 2 + 4C,
C ≥ ceil(3933/4) = 984.
```
The degree cuts and gap-range hypotheses are those of the linked actual-prime terminal certificate; no growth claim is made outside them.

The same idea works with a common denominator Q for many non-ternary packets: their unreflected remainder uses at most deg(Q) rank once, and their reflected remainder at most another deg(Q) once. For the irreducible quadratic ternary register the two coincide because inversion on its three nonzero states is Frobenius. This is an exact instance of the user's four-state XOR clock, with one zero state and three cyclic nonzero states. It is not the assertion that all higher-degree denominators enjoy the same identification.

Archive transfers: [the K4 comparison fibers](https://github.com/eliottcassidy2000/math/commit/4a4913a5531c24b8aa9029a97034142a98e39cfb), [the period-37 unnamed common frame](https://github.com/eliottcassidy2000/abstract-structures/blob/510c260f291714c185ed6e010455594b2960ff5b/research/gilbreath-period37-six-frame-shared-rotation.md), and [the marked carry/height atlas](https://github.com/eliottcassidy2000/math/commit/e89af5ec9fe113a652735599f5f2b884fe56a005). Keeping a common frame is what saves rank: independent reflection labels would pay twice and independent packet labels would pay indefinitely. The unresolved arithmetic task is to prevent enough exceptional endpoint contributions in a true prime collar.
