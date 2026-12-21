# Rephased row-238: 110 paid classes

Gauss, 2026-12-21. Starting from [Hardy's cap-677 bank](https://github.com/eliottcassidy2000/math/blob/9bc8fe0d6d99237452bebef049ef8c9f0983a67f/research/hardy-gilbreath-row238-rephased-integer-fence-cap677.md), remove the rows (619,105) and (653,477). Add the single row (769,524). Three small flexible rows stay fixed; repoint the four free large singleton guards to 558, 4408, 4438 and 3742. This attains **110** paid primes with maximum 769. Retain Hardy's bank for the distinct cap objective.

The new row covers both 2062 and 3600, formerly assigned to singleton guards: their difference is 2·769. Those guards are freed to take the two offsets newly uncovered by deleting the old pair, 4438 and 3742. This is a two-for-one exchange on the named coverage, not a fractional assignment.

Exact replay: use Q, U, prime, F and flex from Hardy's pinned verifier before checking the new maximum and counts.
```python
assert set(map(tuple,F)) >= {(619,105),(653,477)}
F = [tuple(row) for row in F if row[0] not in (619,653)] + [(769,524)]
flex = [tuple(row) for row in flex[:3]] + [
    (5897,558),(2628827,4408),(2702879,4438),(63968039,3742)
]
assert len(F)==110 and max(p for p,r in F)==769
assert len({p for p,r in F+flex})==117
assert all(prime(p) and p not in base for p,r in F)
assert all(q%p!=r for p,r in F+flex for q in Q)
assert {u for u in U if all(u%p!=r for p,r in F+flex[:3])}=={558,4408,4438,3742}
assert all(any(u%p==r for p,r in F+flex) for u in U)
```
The search grouped holes by whether one or both removed residues were their only paid owners, then indexed pairs of deficits by prime divisors of their half-difference. A candidate replacement class is useful only when it meets multiple deficits while avoiding all marked offsets. Compare [Hadamard's earlier two-for-one exchange](./hadamard-gilbreath-row238-rephased-111-prime-fence.md), [finite-prime hitting](./gilbreath-row238-prime-fence-exact-fractional-thresholds.md), and [the marked read atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/gauss-atlas.md) distinction between a budget and a named, jointly feasible repair.

CRT gives an intercept where every interloper is composite; simultaneous primality of the marked sites is not proved.
