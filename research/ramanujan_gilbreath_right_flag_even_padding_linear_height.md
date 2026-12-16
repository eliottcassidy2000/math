# Even padding cannot keep the right isolated Gilbreath flag at bounded height

The [central 00100 parity crop](https://github.com/eliottcassidy2000/abstract-structures/blob/921987409f6517cff17350ca64dcbee64da341ea/abstract-concepts/gilbreath-centered-unit-flag-parity-run-obstruction.md) has two parity histories with no run of four ones. On the right history the first odd entry is always the third from the right. The [zero-padding proof](https://github.com/eliottcassidy2000/math/blob/af695f42e4dd7ff9411514151f6f2fcdfd73c95f/research/weil-gilbreath-zero-padded-flag-forced-triangular-growth.md) forces triangular growth when the padding is literally zero. We allow **arbitrary positive even padding**, varying at every site and depth.

**Theorem.** Starting from terminal integer row (0,0,1,0,0), any flag-free reverse lift on the right parity lineage that reaches depth d has some height at least d−1 (sharpened to the exact minimum below). Thus it cannot have a depth-independent finite height cap, even with arbitrary integer padding. This is a lower bound across the rows, not a bound asserting that the deepest row alone has height d−1. It does not treat the reflected lineage or actual consecutive primes.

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

Replay: exhaustive two-register transitions for caps 1–18, relaxing the rest of the row entirely, with 8,483 candidate successor checks. The relaxation retained no state after depth B+1 at any checked cap B. The full sharp extension follows.

## Exact cap and a full even-strip construction

In fact the exact minimum cap through reverse depth d≥1 is **d for d≡0,1 mod 4 and d+1 for d≡2,3 mod 4**. To upgrade the previous lower bound to d, note that a final minus needs c_d≥y_(d−1)+1≥d. If there is no final minus then y_d≥d.

Write z_t for the last suffix entry. By the parity cycle it is odd exactly for t≡1,2 mod 4. Suppose the cap is d.
* At d≡2 mod 4 a final minus is impossible, since the odd c_d would have to be ≥d and thus >d. Therefore y_d≥d; the previous z_(d−1) is odd and requires z_d=y_d+z_(d−1)>d.
* At d≡3 mod 4 a final plus leads to the same contradiction. If there is a final minus, c_d≤d and y_(d−1)≥d−1 force c_d=d, y_(d−1)=d−1, and y_d=1. The earlier z_(d−2) is odd, so z_(d−1)≥y_(d−1)+1=d. It too is odd and forces z_d=y_d+z_(d−1)>d.

For equality, choose c_t to be the greatest odd integer ≤t for t≥1 and the suffixes
```
(c_t,y_t,z_t) =
  (t,1,1)       for t=1 mod 4,
  (t−1,t,t+1)   for t=2 mod 4,
  (t,1,t+1)     for t=3 mod 4,
  (t−1,t,0)     for t=0 mod 4.
```
This satisfies both suffix difference recurrences with no downward odd step; start from (1,0,0). The required rightmost padding value p_t=c_t−c_(t−1) is always 0 or 2. To realize the **entire** even strip, divide its entries by two. In a binary strip absolute difference is XOR. At each reverse step prescribe the terminal strip bit p_t/2 and take the unique XOR preimage backwards. Start with two zero bits, and multiply the resulting strip by two. All its differences are even; the suffix boundary difference c_t−p_t=c_(t−1) is an allowed rise. This constructs one infinite reverse lift, with the claimed height optimum at every depth, rather than a collection of independently optimized rows.

Exact replay checked the whole strip, absolute differences, signs and optimal cap through depth 250. Thus nonzero even padding reduces the zero-strip triangular cap to linear, but it cannot make it bounded. The reflected lineage and the prime-2 wall remain separate.
