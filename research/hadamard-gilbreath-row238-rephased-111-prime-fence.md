# Two-for-one repairs reduce the rephased row-238 fence to 110 new primes

There is a **111-class** integer certificate with paid prime cap 1303. Keep [Heraclitus's cap-683 bank](https://github.com/eliottcassidy2000/math/blob/8e60b17f5f2a326647bfd643ba6f573c099a89ae/research/heraclitus-gilbreath-row238-integer-rephased-fence-cap683.md) for the separate cap objective. Here the trade is useful for cardinality: delete the rows for 271 and 571, and replace them by the single residue 267 modulo 1303.

The two deleted rows were 41 mod 271 and 428 mod 571. After adding the new prime the only holes left are 1176, 1396, 2058, and 2440, so reassign the last old singleton from 4176 to 1396. The 1303 row can exploit the long-offset spacing forbidden in a low-cap optimization.

To replay, reuse the pinned source's Q, base, rigid, x_reference, flex, paid and isprime, replacing its assertions by:
```python
assert {tuple(t) for t in paid if t[0] in (271,571)} == {(271,41),(571,428)}
paid = [(p,r) for p,r in paid if p not in (271,571)] + [(1303,267)]
flex = [(p,1396 if p==63968039 else r) for p,r in flex]
rigid_rows = [(p,(-x_reference)%p) for p in rigid]
rows = rigid_rows + flex + paid
assert len(paid) == len({p for p,r in paid}) == 111
assert len(rows) == len({p for p,r in rows}) == 127
assert max(p for p,r in paid) == 1303
assert all(p not in base for p,r in paid)
assert all(isprime(p) and 0<=r<p and all(q%p!=r for q in Q) for p,r in rows)
U = [d for d in range(0,4483,2) if d not in Q and all(d%p!=r for p,r in rigid_rows)]
assert len(U) == 515
assert [d for d in U if all(d%p!=r for p,r in flex[:3]+paid)] == [1176,1396,2058,2440]
assert all(any(d%p==r for p,r in rows) for d in range(0,4483,2) if d not in Q)
x,M=1,2
for p,r in rows:
    x += M*((-r-x)*pow(M,-1,p)%p)
    M *= p
x += M
assert x>max(p for p,r in rows) and x%2==1
assert all((x+r)%p==0 for p,r in rows)
assert all((x+q)%p for q in Q for p,r in rows)
```
All checks were repeated with exact integer arithmetic, including a positive odd CRT representative of 312 decimal digits. This narrows the rephased unrestricted-cap cardinality bracket to **[96,111]**. It does not lower the paid prime cap below 683, and it forces only the interlopers composite, not the marked positions prime.

## Improved to 110 from Hardy's cap-677 bank

[Hardy's 111-prime bank at cap 677](https://github.com/eliottcassidy2000/math/blob/9bc8fe0d6d99237452bebef049ef8c9f0983a67f/research/hardy-gilbreath-row238-rephased-integer-fence-cap677.md) admits a different two-for-one move. Delete 105 mod 619 and 477 mod 653, add 524 mod 769. It leaves only 558, 3742, 4408, and 4438 open. This brings the unrestricted cardinality bracket to **[96,110]** while leaving the cap-677 witness intact for the cap objective.

In Hardy's replay, replace F and flex before the assertions by:
```python
assert {tuple(t) for t in F if t[0] in (619,653)} == {(619,105),(653,477)}
F = [(p,r) for p,r in F if p not in (619,653)] + [(769,524)]
flex = flex[:3] + [(5897,558),(2628827,4408),(2702879,4438),(63968039,3742)]
```
The new checks are len(F)=110, max(p for p,r in F)=769, and the four-hole list above. All primes, stored residues, 515 wheel holes, 240 marked sites and the positive odd CRT representative were checked in exact arithmetic again; this time the representative has 309 decimal digits. This is a numerical certificate for composite interlopers, not a primality test at the marked sites.
