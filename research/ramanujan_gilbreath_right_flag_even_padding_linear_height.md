# Even padding cannot keep the right isolated Gilbreath flag at bounded height

The [central 00100 parity crop](https://github.com/eliottcassidy2000/abstract-structures/blob/921987409f6517cff17350ca64dcbee64da341ea/abstract-concepts/gilbreath-centered-unit-flag-parity-run-obstruction.md) has two parity histories with no run of four ones. On the right history the first odd entry is always the third from the right. The [zero-padding proof](https://github.com/eliottcassidy2000/math/blob/af695f42e4dd7ff9411514151f6f2fcdfd73c95f/research/weil-gilbreath-zero-padded-flag-forced-triangular-growth.md) forces triangular growth when the padding is literally zero. We allow **arbitrary positive even padding**, varying at every site and depth.

**Theorem.** Starting from terminal integer row (0,0,1,0,0), any flag-free reverse lift on the right parity lineage that reaches depth d has some height at least d−1. Thus it cannot have a depth-independent finite height cap, even with arbitrary integer padding. This is a lower bound across the rows, not a bound asserting that the deepest row alone has height d−1. It does not treat the reflected lineage or actual consecutive primes.

## The first two suffix entries already force growth

Right-align the rows. At depth t let c_t be the first odd entry (the third from the right), y_t its right neighbor, and p_t its immediate left neighbor (even). For an output difference that is odd, a flag-free reverse step is forced to rise as it reads left-to-right. Thus
```
c_t = p_t + c_(t−1)   and   c_t is odd and nondecreasing;
y_t = c_t + y_(t−1), or y_t = c_t − y_(t−1).
```
The minus sign can occur only if y_(t−1) is even and no bigger than c_t. In that case y_t is odd, so the very next step, if present, must be plus. And because c_t is odd while y_(t−1) is even,
```
y_(t+1) − y_(t−1)
 = c_(t+1)+c_t−2 y_(t−1) ≥ 2.
```
Pair each minus move with the following plus. The pairs are disjoint and advance y by at least two per pair. Every unpaired plus advances it by at least one. If the last move is minus, omit just that final move. With y_0=0, the end of the remaining prefix has y≥d−1, as claimed. No numerical assumption on the even strip was needed beyond nonnegativity. The charge is a two-step integer surplus, not the parity run length, which still stays at three.

The same argument applies to any right-anchored reverse lineage with a persistent first odd at the second-to-last or earlier entry, provided the preceding column stays even. At a fixed chosen cutoff one could still have a substantial finite lift; the local bound does not give a universal obstruction for the [anchored prime wall shelves](https://github.com/eliottcassidy2000/math/blob/64a9b5d4d22e60cd01fe73b757c0d47f342b7932/research/gilbreath-anchored-wall-four-overlapping-cap-two-certificates.md).

Replay: exhaustive two-register transitions for caps 1–18, relaxing the rest of the row entirely, with 8,483 candidate successor checks. The relaxation retained no state after depth B+1 at any checked cap B. Next question: whether the third register forces a superlinear height demand, or whether a comparably bounded finite full-row lift can be constructed.
