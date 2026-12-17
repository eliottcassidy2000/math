# Physical safe banks: prescribe all local inflation depths, at a sharp speed count

Continue the [dyadic canonical-kernel construction](https://github.com/eliottcassidy2000/abstract-structures/blob/044778f2378f6533a210d82872ac50782c884325/abstract-concepts/runner-safe-bank-canonical-kernel-odd-orbit-inflation.md) and the [consecutive-power CRT orbit presentation](https://github.com/eliottcassidy2000/math/blob/77f1d4ea4a4fba5d8f1bc8faff82e349fb0e91d6/research/ramanujan-lonely-runner-joined-crt-orbit-smith-law.md). Let L>=2 be the least common multiple of raw orbit factors. Independently prescribe a nonnegative inflation depth h_p at **every prime dividing L**. The minimum number R of physical speeds in this consecutive-power one-hit model is
`
R = L   unless L is even and h_2=0;
R = 2L  if L is even and h_2=0.
`
Infinitely many prime column clocks attain that budget. The radius is allowed to vary; this does not construct the inflation at fixed radius 1/16 and does not prove a runner-count conjecture.

## Universal lower bound and dyadic exception

Let d_i be the multiplier-orbit lengths. A long orbit has d_i>R; assume there is at least one, as L>1. Put g=gcd(R, all long d_i), D=sum of the long lengths, and s=number of short orbits. The raw orbit factors are R/gcd(R,d_i) for the long orbits and 1 otherwise, so L=R/g. The [canonical-kernel formula](https://github.com/eliottcassidy2000/abstract-structures/blob/044778f2378f6533a210d82872ac50782c884325/abstract-concepts/runner-safe-bank-canonical-kernel-odd-orbit-inflation.md) gives kernel order K=(D+(s-1)R)/g; h_p=v_p(K). In this formula the determinant has the correct nonzero sign because with L>1 the raw window does not cover the whole long orbit, and 0 is a short orbit.

Thus L divides R. If R=L is even, g=1. Then D is even: the even long orbits contribute even lengths and negation pairs the odd long orbits. Indeed negation commutes with the multiplier and if it preserved an odd orbit it would act trivially on it, so the entire orbit would consist of fixed points of negation, whose multiplier orbits have length one. Thus K is even whenever R=L is even. This proves the extra factor of two in the one exceptional regime. The argument permits composite columns as well as primes.

## Simultaneous prime-clock construction

Set g=1 in the ordinary regime, g=2 in the exceptional regime; set R=gL. Choose an odd prime r>L and d=g r. Then d>R and gcd(R,d)=g. Use a prime column size n>2d, chosen as follows:
* Impose n=1 mod d, so there is a multiplier u of exact order d mod n.
* If 2 divides L, prescribe v_2(n−1)=v_2(g)+h_2. This is a positive integer by the choice of g, and it includes the power of 2 required by d.
* For each odd p dividing L, require n=1+p^(h_p) mod p^(h_p+1) if h_p>0, and n=2 mod p if h_p=0.

All residues are units in one combined arithmetic progression by CRT: r>L, and the only overlap of these moduli with d is the compatible power of 2. [Dirichlet's theorem, original proof in translation](https://arxiv.org/abs/0808.1408) supplies infinitely many n. In particular, n need not be a prime power of one fixed prime. No claims are made about extra primes outside L that divide K.

For an explicit physical clock put m=2n+1 and Q=mn. At radius 1/(2n), the strict bad centered arc is −n,...,n, exactly one point per row mod m. Take the R positive speed representatives with CRT coordinates (1,u^(−j)), 0<=j<R. Every speed is a unit, and they are distinct because d>R. The bad-row positions are successive powers u^j of the one base point. Since n is prime, the only short orbit is 0 and all other orbits have length d. Hence K=(n−1)/g and the attempted depths are exactly the prescribed ones. For each p|L the canonical kernel is p^(v_p(L))G_p; the extension is nonsplit just at the primes dividing L with h_p>0.

There is also a closed group formula in this construction. Put t=(n−1)/d. Ignoring common free directions, the safe torsion is (Z/L)^(t−2) plus Z/(LK), and the combined torsion is (Z/L)^(t−1). To see it, collapse the raw differences within each long orbit, which identify the column coordinates along the g residue classes of the window step R. If t_i is the sum of those g coordinates (a primitive generator) in orbit i, a raw row there becomes L t_i; the all-ones row becomes e_0+b sum t_i with b=d/g coprime to L. The singleton's safe row gives b sum t_i=0, and each long safe row imposes e_0=L t_i. In variables t_1 and t_i−t_1, the differences are L-torsion. Their sum can be made the first difference coordinate, so the last two generators have relations L y=0 and K t_1+b y=0. Their determinant has magnitude LK and gcd of entries is one. The remaining differences give the t−2 copies of Z/L. Adding the raw singleton imposes e_0=0 and recovers the combined group. The free rank common to both is t(g−1).

## Two literal checks at L=6

| Desired (h_2,h_3) | R | d | n | u | Q | K |
|---|---:|---:|---:|---:|---:|---:|
| (0,2) | 12 | 14 | 127 | 63 | 32385 | 63 |
| (3,0) | 6 | 7 | 281 | 59 | 158203 | 280 |

The first safe torsion is (Z/6)^7 plus Z/378; the second is (Z/6)^38 plus Z/1680. In both cases the physical bad union was replayed against the marked orbit rows by direct integer comparison for every time numerator. The two clocks exhibit opposite choices for which shared prime is nonsplit.

For contrast a **single** runner at fixed radius 1/16 can already have unbounded raw cyclic Smith torsion, as in [the fixed-sixteenth family](https://github.com/eliottcassidy2000/math/blob/f3d3029e6299b952c187afc415044c0fcfb2bd71/research/lonely-runner-single-crt-exact-sixteenth-unbounded-smith.md). That does not yield the present nonsplit safe extension: a rank-one winding kernel is repaired differently, and fixing 1/16 does not maintain the one-hit radius as n grows.
