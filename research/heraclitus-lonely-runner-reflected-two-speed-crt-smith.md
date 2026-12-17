# The two-speed reflected CRT intersection has an exact Smith cokernel

The [one-speed tensor calculation](https://github.com/eliottcassidy2000/math/blob/d2afcc8b451a8c9d821a28d7a0ba5857cde6ffb7/research/lonely-runner-kleene-blind-clock-and-crt-interval-torsion.md) requires imposing all tests in the **same labeled chart**. Here is a first nontrivial componentwise AND with a full integral answer. At the 1/14 threshold, two reflected unit speeds give cokernel Z^6 ⊕ Z/3, compared with Z/6 for the one-speed chart. The inclusive two-speed rank over Q is 8, remains 8 mod 2, and drops to 7 mod 3.

Let 3≤q<r be coprime, Q=qr, and choose v by v≡−1 mod q and v≡1 mod r. The physical CRT entry at t is 1 iff both ||t/Q|| and ||vt/Q|| pass threshold 1/q. Set h=floor(q/2), a=floor(h/2). For **inclusive** threshold the integral cokernel of the q×r matrix is

| q | Cokernel |
|---|---|
| odd, h odd | Z^h |
| odd, h even | Z^h ⊕ Z/a |
| even | Z^(h−1) ⊕ Z/a |

For **strict** threshold, or if the marked column y=t mod r=0 is dropped under either convention, the cokernel is

| q | Cokernel |
|---|---|
| odd | Z^h ⊕ Z/a |
| even, h even | Z^h |
| even, h odd | Z^h ⊕ Z/a |

Use Z/0=Z and Z/1=0. In particular the degenerate q=3 strict case has Z².

## Proof by the reflected physical row

Relabel the row by z=r^(-1)t mod q and let s=r^(-1)y mod q. In column y write t=y+rj with 0≤j<q. If y≠0, the first test passes for j=1,…,q−2 under both conventions, so its excluded rows are z=s,s−1. The second speed keeps y but sends z to −z. Thus the joint column excludes the reflection orbits [s] and [s−1], with duplicate orbits excluded only once. All s occur with 1≤y≤r−1. At y=0 the inclusive column excludes only [0]; the strict column excludes [0],[1].

The equal-value-on-orbits row sublattice is primitive: each orbit vector is the sum of its distinct standard basis vectors and has a unimodular complement. On the orbit coordinates 0,…,h write U=Σ_i e_i. Generic columns are U−e_i−e_(i+1), i=0,…,h−1. When q is odd there is one extra column U−e_h, from the middle adjacency folding onto a single orbit. The marked column is U−e_0 in the inclusive case and U−e_0−e_1 in the strict case; the latter was already present. The complementary row quotient is free of rank q−h−1.

In the orbit quotient the generic adjacent relations give e_i alternating between b=e_0 and U−b. If q is odd, e_h=U forces the parity class of h to be U and all other e_i to be zero. Summing gives aU=0. The inclusive marked relation e_0=U adds no relation for h even and kills U for h odd. If q is even and unmarked, write h=2j or 2j+1. For h=2j, summing gives b=(1−j)U and the orbit quotient is free cyclic. For h=2j+1, summing gives jU=0 with b free. If marked, b=U, so summing leaves aU=0 in either parity. These presentations are exact over Z, not inferred from ranks in fields.

## What replays and where the boundary is

For any named q,r, the orbit generators and seam relation give a finite receipt, verifiable by direct CRT arithmetic. Its proof never uses an emitter's program index. Conversely, the [Kleene obstruction for a total blind clock](https://github.com/eliottcassidy2000/math/blob/d2afcc8b451a8c9d821a28d7a0ba5857cde6ffb7/research/lonely-runner-kleene-blind-clock-and-crt-interval-torsion.md) is tight about its totality promise: an index-only **partial** search can dovetail the checker on all rational times and emit the first acceptance it sees, and halts for every valid presentation having a rational witness. Thus self-reference does not rule out that semidecision, nor does it replace the common physical t that makes this two-runner tensor meaningful. The calculation is for threshold 1/q and this reflected unit pair, not arbitrary speeds or the continuous conjecture.

Exact replay compared 1,344 ranks in characteristics 2,3,5,7,11,13,17, using every coprime r in q+1,…,q+5 for 3≤q≤30, with both endpoint conventions. At (q,r)=(14,15) the inclusive ranks mod 2,3,5 are (8,7,8); the strict ranks are (7,6,7).
