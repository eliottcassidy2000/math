# Shared anti-Hadamard clocks attain the uniform verifier onset scale

**Proved.** For n repeatable predicates, the worst stabilization onset of the singleton multicover defect is
```
n^((1+o(1)) n)
```
in the leading exponent. The lower bound already holds with fractional slope **two**, least eventual period **one**, and only O(n) rival failure supports. This matches [Euler’s uniform O(n Δ²) ceiling](https://github.com/eliottcassidy2000/math/blob/d73d656674c32152670f829be1beffdd8fd1ef58/research/singleton-multicover-uniform-onset-ceiling.md) on that scale, where Δ=floor(n^(n/2)). It strengthens the earlier [disjoint large-period join](anti-hadamard-verifier-sharp-period-and-superexponential-onset.md), which only yielded a lower exponent of one half, by sharing the entire ill-conditioned frame as in the [shared dyadic compiler](https://github.com/eliottcassidy2000/math/blob/351b967bf0211c49dd5de6bf80758a365986ea61/research/singleton-verifier-shared-dyadic-clock.md).

## Shared primitive frame

Take an n×n sign matrix U from [Alon–Vũ](https://web.math.princeton.edu/~nalon/PDFS/av1.pdf#page=3), with an inverse entry of magnitude at least n^((1/2−o(1))n). Choose a sign vector b aligned with the corresponding inverse row. Flip columns of U to make the nonzero coordinates of w=U⁻¹b positive, and discard the zero coordinates. Call the resulting rectangular matrix V and use w for the retained positive vector. The columns of V remain independent, and Vw=b. Write w=c/D, where c is a positive integral vector and D is the *least* positive common denominator. In particular gcd(D,c_1,…,c_m)=1. Put R=||w||_∞, still at least the large inverse entry.

Take coordinates x in the retained frame, and four more coordinates t,s,s1,s2. Include n full sign rows with coefficients
```
V_i on x;    −b_i on t,s;    +b_i on s1;    −b_i on s2.
```
Choose any one row and include two extra rows: one exchanges its signs on s1 and s2, the other exchanges its signs on s and s1. For every row use its positive and negative index sets as two rival failure supports. These supports are complementary. They are nonempty because the rows annihilate a positive real vector obtained by taking t=s=s1=s2>0 and x=w(t+s)>0. There are at most n+4 probes and 2n+4 supports.

At exact cost 2k, complementary supports must both have weight k. Thus the weights must annihilate the full sign rows. Subtracting the two new rows from the chosen original forces s1=s2=s, after which the old rows say Vx=b(t+s). Column independence gives x=w(t+s). Conversely these equations guarantee exactness when total weight is 2k. A positive real solution scaled to k=1 proves that the fractional slope is exactly two.

## Exact arithmetic onset

Integer x requires D | (t+s), since gcd(D,c)=1 across the entire c list. Write t+s=Dm with integer m≥0. Then x=cm, and any integer 0≤s≤Dm is allowed. Half the total weight is
```
k = q m + s,        q = (Σ c_i + D)/2.
```
The number q is integral: the integer null vector with m=1 and s=0 is split into equal integer halves by every original row. Therefore the exact-cost levels are precisely
```
E = union_(m≥0) ([qm,(q+D)m] ∩ Z) = ⟨q,q+1,…,q+D⟩.
```
Consecutive generators imply least eventual period one. Two consecutive level intervals first meet or touch as integer intervals when Dm≥q−1. The final gap is therefore immediately before level
```
K = q ceil((q−1)/D).
```
The claim is for q>1; at q=1 there is no gap. Here q≥D(R+1)/2, so for the large n under consideration K≥const·D R²≥const·R². Thus the onset is at least n^((1−o(1))n). Relabeling by the actual number of predicates only improves the lower bound; padding with duplicate predicates if needed has no effect on the optimum. Together with the uniform upper bound this establishes the leading exponent one.

## Why sharing matters

A separate copy of the anti-Hadamard matrix would consume another n coordinates and lose half the leading exponent. The two new rows only force agreement of the two extra copies of s. They let the phase split slide *inside* each fixed expensive frame: s ranges across an interval of length Dm while x is frozen at cm. The signed integer projection can already reach level one, whereas a nonnegative realization waits for the displayed intervals to touch.

This is compatible with [the binary generator compiler](https://github.com/eliottcassidy2000/abstract-structures/blob/56ebc332e3a0990aeed2273d967e0f3033f1405b/abstract-concepts/singleton-multicover-binary-subset-chain-compiler.md) and [the sparse complementary join](https://github.com/eliottcassidy2000/math/blob/009d380c5d4a5eaa9f44d34bde4b8f550a4b00d8/research/singleton-exact-level-monoid-sparse-complementary-join.md) but needs neither a disjoint join nor a second massive clock. This is a sharp worst-case theorem for finite singleton verification, not a claim that the particular Rule 30 repair verifier exhibits such an onset.
