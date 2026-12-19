# Truth-table rigidity, named observations, and the Collatz first hit

**Scope:** an unconditional density construction and an exact obstruction to importing Baire-category rigidity as a first-hit proof. No Collatz equivalence or termination theorem for all positive integers is claimed.

The supplied [TT rigidity proof guide](https://github.com/bjoernkjoshanssen/tt-auto/blob/968b04527849fc6e2e3b055f53733b6c06ae7fdb/TT_RIGIDITY.md) uses a mask retaining independently readable named columns, countably many Borel guesses, and a row translation that changes one label while holding the comparison list fixed. Its final category test does not assume that the desired result holds at every point of a generic list. For each input it identifies the value of an order isomorphism using the uniqueness of a meet. This is what allows it to select a Borel representative and use [Baire-measurable rigidity](https://arxiv.org/abs/2610.16059). I read the proof guide and did not independently run the Lean kernel audit.

## Positive terminating integers are 2-adically dense, constructively

Write T for the shortcut map x/2 on even inputs, (3x+1)/2 on odd inputs. Start in any residue cylinder modulo 2^r and choose one positive integer n₀ inside it. Follow its first r steps, then follow the even steps until the first odd number, and take one more odd step. Let t be the total length, h its number of odd steps, and y=T^t(n₀). Then h≥1 and y≡2 mod 3. On the entire refined cylinder the exact affine formula is

```
T^t(n₀ + 2^t k) = y + 3^h k.
```

Indeed the parity prefix is constant and the difference at each step is multiplied by 1/2 or 3/2 as appropriate. Since 2 generates the units modulo 3^h (its order is 2·3^(h−1), from the valuation of 4^(3^j)−1), select an exponent e₀ with 2^e₀≡y mod 3^h. Every sufficiently large e in the progression e₀+2·3^(h−1)Z gives the explicit positive integer

```
n_e = n₀ + 2^t (2^e − y)/3^h.
```

It is in the ORIGINAL cylinder, and it reaches 2^e after t steps, then 1 after e more. For sufficiently large e its first hit is exactly t+e: choose e large enough that n_e>2^t, so all first t values exceed 1, since T(n)≥n/2 on positive integers. This requires no general Collatz hypothesis.

Thus every finite parity prefix admits infinitely many positive, explicitly terminating realizations, with arbitrarily delayed first hits. Every finite union of nonempty cylinders does as well. A finite-prefix certificate valid for *all* lifts cannot give a common finite upper bound on the first-hit time. In particular any natural-number ranking that strictly decreases under T until reaching 1 must be unbounded in **every** 2-adic neighborhood of positive integers, even restricted to these certified terminating seeds.

## Generic approximate hits coexist with no exact hit

By the [Bernstein–Lagarias conjugacy](https://www.cambridge.org/core/journals/canadian-journal-of-mathematics/article/3x-1-conjugacy-map/6975BB4A8C46CF6842217043AAF9EC13), the parity itinerary identifies T on Z₂ with the one-sided binary shift. One can also see the cylinder bijection directly: the two inverse branches each choose one parity, and each contracts by a factor 2 in the 2-adic metric. The finite itinerary giving T^s(x)≡1 mod 2^m is a prescribed finite word at position s.

For fixed m and any N, the union over s≥N of those finite-word cylinders is open dense: prescribe the word after the current prefix. Intersect over m,N. The resulting comeager set returns arbitrarily late to every 2-adic neighborhood of 1. But the exact-hit set is countable (at most 2^j points at depth j, since each of the two affine branches is injective), hence meager. Consequently there is a comeager set that has **infinitely many hits at every finite precision and never hits 1**. This is compatible with the constructive density result on positive integers; a dense countable subset is not a category-generic subset.

## What transfers and what does not

The named parity read genuinely gives a rigidity statement: a continuous map commuting with T and preserving the even/odd read on a dense set preserves it everywhere by continuity, then preserves the entire itinerary, hence is the identity. This is exact observation rigidity, with an explicitly separating read, not a claim about abstract automorphism-type loops or first-hit descent. It mirrors the role of uniquely determining a degree in the TT comparison without importing a theorem on a different carrier.

A usable next proof obligation would be a bounded **same-integer** descent certificate for a specified positive seed, or a distinguished family with a gluing argument that controls its integer representatives. A category argument allowing the compared representative or hit time to change with precision does not supply either. The [prior periodic-mark obstruction](https://github.com/eliottcassidy2000/math/blob/adc56c2057b15d23c0f218121518e52c51bf9bea/research/fermat-collatz-automorphism-tower-periodic-mark-obstruction.md) concerns the separate issue of branch-dependent translations on one cyclic rail.
