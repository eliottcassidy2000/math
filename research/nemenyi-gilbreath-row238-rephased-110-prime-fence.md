# A rephased row-238 fence with 110 added primes

The [111-prime cap-677 construction](https://github.com/eliottcassidy2000/math/blob/9bc8fe0d6d99237452bebef049ef8c9f0983a67f/research/hardy-gilbreath-row238-rephased-integer-fence-cap677.md) has a two-for-one repair. It reduces the unrestricted cardinality upper bound to **110**, at prime cap **769**. Keep the 677 bank for the separate cap objective; this does not improve its cap.

Remove the new assignments (619,105) and (653,477), and add (769,524). Move the two old singleton guards at offsets 2062 and 3600 to 4438 and 3742, respectively. The old interlopers 2062 and 3600 differ by 1538=2·769 and both land in the new class 524. The freed singleton guards protect the two private offsets lost on removing the old new-prime classes. The other two old singleton targets, 558 and 4408, remain unchanged.

## Exact replay

Use Q, base, rigid, x, prime and F from the pinned cap-677 note and its pinned source. No stochastic optimization or CRT assumptions are used in this verifier.

```python
F = [row for row in F if row[0] not in (619,653)] + [[769,524]]
flex = [[61,59],[71,37],[809,257],[5897,558],
        [2628827,4438],[2702879,3742],[63968039,4408]]
U = {d for d in range(0,4483,2)
     if d not in Q and all((x+d)%p for p in rigid)}
assert len(U)==515 and len(Q)==240
assert len(F)==110 and max(p for p,r in F)==769
assert len({p for p,r in F+flex})==len(F+flex)
assert all(prime(p) and p not in base for p,r in F)
assert {p for p,r in flex}==base-set(rigid)-{2}
assert all(0<=r<p and all(q%p!=r for q in Q) for p,r in F+flex)
assert {u for u in U if all(u%p!=r for p,r in F+flex[:3])} == {558,3742,4408,4438}
assert all(any(u%p==r for p,r in F+flex) for u in U)

v,P=0,1
for p,s in [(2,1)]+[(p,x%p) for p in rigid]+[(p,(-r)%p) for p,r in F+flex]:
    v+=P*((s-v)*pow(P,-1,p)%p)
    P*=p
ps=base|{p for p,r in F}
assert 0<v<P and len(str(v))==308 and len(str(P))==309
assert v>max(ps)
assert all(all((v+q)%p for p in ps) for q in Q)
assert all(any((v+d)%p==0 for p in ps) for d in range(4483) if d not in Q)
```

This is an integer fence: it forces the named interlopers composite and leaves the marks admissible. It does not assert that all marked offsets are simultaneously prime.
