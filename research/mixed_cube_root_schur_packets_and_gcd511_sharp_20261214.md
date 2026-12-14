# Mixed cube-root Schur packets beyond prime-level matching

Kaczynski's [mixed lift](https://github.com/eliottcassidy2000/math/commit/1ab02759b9397772385581746e1c7b3b43b4c429) lifts an existing prime-level packing. Euler's [six-class construction](https://github.com/eliottcassidy2000/abstract-structures/commit/e1430a64abcae7b627bdad425bff0649ca3315fe) produces that base packing when the odd doubling order is prime to 3. The following mixed-stratum result needs no prime-level perfect matching.

**Lemma.** Let odd (d) have at least two distinct prime divisors, all (1\bmod 3), and let doubling have odd order mod (d). Then the unit doubling orbits modulo (d) partition into Schur triples.

For every prime power dividing (d), the local unit group has exactly two primitive cube roots. (The field roots lift uniquely, since their derivative (3x^2) is a unit.) By CRT there are (2^r) global choices that are primitive in all (r) coordinates. The cyclic group (H=\langle 2\rangle) contains at most two elements of order 3, so at least one choice (w) lies outside (H). It satisfies (1+w+w^2=0\pmod d), since this holds in every coordinate. In (U_d/H) its order is 3, and (-1) has order 2 because (H) has odd order. Each coset of their order-six subgroup splits into ((a,aw,-aw^2)) and ((-a,-aw,aw^2)); these are literal Schur equations and distinct orbit labels. No independent choice of phase per summand is allowed. Multiplication by (g/d) carries this partition to the stratum of additive order (d) in (\mathbb Z/g).

**Sharp mixed-stratum example.** For (g=511=7\cdot73), doubling orders are (3,9,9) at (7,73,511). The nonzero strata have (2,8,48) orbits, respectively, all odd. The two prime strata cannot partition separately because their sizes are not multiples of three. The mixed stratum can, for instance using (w=137) (its reductions are (4,64) and (137^3=1\bmod511), yet (137\notin H)). Even allowing arbitrary triples separately in each stratum can give at most (0+2+16=18) triples. Allowing cross-stratum triples gives **19**, the absolute upper bound from the 58 orbits. Certificate, listing the actual representatives ((a,b,a+b\bmod511)):

```text
15 292 307
19 346 365
63 359 422
37 348 385
61 303 364
77 410 487
25 170 195
11 133 144
17 225 242
75 222 297
39 503 31
59 223 282
13 116 129
35 55 90
51 343 394
125 351 476
1 47 48
41 425 466
57 373 430
```

Replay (ordinary integer arithmetic; no optimization or heuristic needed to verify):
```python
N=511
rows=[[15,292,307],[19,346,365],[63,359,422],[37,348,385],[61,303,364],[77,410,487],[25,170,195],[11,133,144],[17,225,242],[75,222,297],[39,503,31],[59,223,282],[13,116,129],[35,55,90],[51,343,394],[125,351,476],[1,47,48],[41,425,466],[57,373,430]]
def orbit(x):
    y=2*x%N
    m=x
    while y!=x:
        m=min(m,y)
        y=2*y%N
    return m
all_orbits={orbit(i) for i in range(1,N)}
assert len(all_orbits)==58
assert all(0<a<N and 0<b<N and 0<c<N and (a+b)%N==c for a,b,c in rows)
seen=[orbit(x) for row in rows for x in row]
assert len(seen)==len(set(seen))==57
assert all_orbits-set(seen)=={239}
```
By the [odd-orbit short-hop bound and Schur route construction](https://github.com/eliottcassidy2000/math/commit/5813ae3adf3ccc94f16ac886cf287054caeb969f), the exact three- and four-hop counts at terminal gcd 511 are therefore ((m+1)/2-10) for every admissible (m). This is a finite local route theorem, not global Satake realization or an absolute shtuka. The same six-class cancellation is **not** an Erdős–Straus divisor certificate: the modulo-7 divisor-residue example ({1,2,4}) is closed under cube-root rotation, but contains no antipodal pair. That branch needs a minus sign in the same reachable residue set, not three-way additive cancellation.

## Archive draws and their use

- [March even-graph versus tournament flip](https://github.com/eliottcassidy2000/math/commit/a73d80dbd75b52005ddf3aea03185608b86ca3fa): equal cardinalities do not transfer the legal move. This is why the certificate keeps representatives realizing addition, not just congruent packet sizes.
- [July equilateral simplex/null-quadrature attempt](https://github.com/eliottcassidy2000/math/commit/1c51b778b90124f40b23266e71a8c027cd035f38): the (omega)-coordinates isolate a cubic phase. Here the retained, exact identity is (1+w+w^2=0); the archive's unresolved analytic boundary step is not used.
- [November odd-cycle packing polynomial](https://github.com/eliottcassidy2000/math/commit/557a67f0990478206285b8acd1bd39b274ee1807): count disjoint supports rather than individually valid subobjects. The analogous constraint here is one use per doubling orbit, even across additive-order strata.
