# A Pythagorean move and a five-slot local cover for Pollock

This extends the [solid-symmetric dyadic chart](https://github.com/eliottcassidy2000/math/blob/2011977b336d355f4edc2e7949d4b3c884aeaad1/research/hardy-pollock-tetrahedral-symmetric-four-slot-dyadic-image.md), the [rhombic dodecahedron / truncated octahedron score coordinates](https://github.com/eliottcassidy2000/math/blob/af48d4a078d3554b81ff79ee1958d5eae6b6b1ac/research/hardy-tournament-score-solids-four-state-parity-quotient.md), and the archived [norm-preserving Pythagorean clock](https://github.com/eliottcassidy2000/math/commit/7b35412ffd3992e0dfa7c24e5c33782429bfbd89).

Put T(u)=(u³−u)/6, O(u)=(2u³+u)/3. The four indices m+x+y+z, m+x−y−z, m−x+y−z, m−x−y+z give totals 4T(m)+2R and 4O(m)+8R, where R=m(x²+y²+z²)+2xyz.

## A literal move, and its carry off the square plane

The score-solid axes are the variables x,y,z. The even-coordinate-sum FCC difference lattice (rhombic dodecahedral Voronoi cell) has a square slice z=0. The truncated octahedron shell consists of signed permutations of (0,1,2). Both diagrams have coordinate-plane slices on which xyz vanishes; throughout such a slice the four-slot residual sees only the squared norm, not the orbit under signed permutations. Thus for any Pythagorean triple a²+b²=c² we can replace (a,b,0) by (c,0,0) without changing the sum, even if these are distinct signed-permutation orbits. This move preserves coordinate-sum parity by reduction of the norm mod 2. On a parallel slice at coordinate z, the two residuals differ by exactly 2abz. For a primitive triple 12 divides ab, so the displacement is invisible modulo 24 but not generally over the integers. For (3,4,5) and m=9 the positive index packets (16,8,10,2) and (14,14,4,4) have the same tetrahedral total and the same octahedral total. These are exchanges between representations, not new target values from the move in the central plane.

## All odd local restrictions on the residual

For a prime p dividing m, modulo p the polynomial is 2xyz. Setting y=z=1 attains every target and has unit x derivative; it lifts to every target in Z_p.

When p does not divide m, scale x,y,z by m and the target by m³. For Q=x²+y²+z²+2xyz and quadratic character χ (χ(0)=0), the number in the fiber over t in F_p is exactly

    p² + 1 + p χ(t−1)(3+χ(t)).

Indeed Q=z²+(x+zy)²+(1−z²)y². For z≠±1 the binary form has p−χ(z²−1) solutions at a nonzero level; at level zero add p χ(z²−1). This follows by factoring in the split case and using the norm from the quadratic field in the nonsplit case. The character sum Σ_z χ(z²−1)=−1 follows by counting (z−v)(z+v)=1. The two exceptional slices contribute 2p(1+χ(t−1)), yielding the formula. The only singular points are the origin (t=0) and the four sign triples with product −1 (t=1), by solving x=−yz, y=−xz, z=−xy. For p≥5 each fiber contains a smooth point, so ordinary one-coordinate lifting gives surjectivity.

For p=3 the same conic slices explain the obstruction directly. At z=0, x²+y²=0 forces x=y=0; at z=±1, 1+(x±y)² never vanishes. Hence a residual divisible by 3 must come from three coordinates divisible by 3, forcing divisibility by 9. Conversely Q(3x,3y,3z)/9=x²+y²+z²+6xyz, which has smooth representatives for 0,1,2 from (1,1,1), (1,0,0), (1,1,0). All units lift as well. Thus at 3 for a unit center the exact image is Z_3^× ∪ 9Z_3. Combined with the earlier dyadic proof, only the places 2 and 3 can obstruct the restricted four-slot scheme at any odd integer center.

## One bounded fifth slot clears all congruence tests at once

For either polynomial f, write D=2 for T or D=8 for O, and let s=N−4f(m). Choose u from 2,…,30 for T or 2,…,64 for O so that

    (s−f(u))/D is integral, belongs to m³{1,2,5} mod 8,
    and is neither 3 nor 6 mod 9.

There is always such a choice. The following complete finite certificate checks every input (576 tetrahedral cases, 2,304 octahedral cases). The dyadic test uses only the first primitive branch from the exact 2-adic image; the 3-test is sufficient even if 3 divides m.

```python
for D, f, U in [(2, lambda u:(u**3-u)//6, 30),
                (8, lambda u:(2*u**3+u)//3, 64)]:
    worst = 0
    for m in (1, 3, 5, 7):
        dyadic = {(m**3*r) % 8 for r in (1, 2, 5)}
        for s in range(72*D):
            candidates = []
            for u in range(2, U+1):
                R, rem = divmod(s-f(u), D)
                if not rem and R % 8 in dyadic and R % 9 not in (3, 6):
                    candidates.append(u)
            assert candidates
            worst = max(worst, min(candidates))
    assert worst == U
```

The same u works at every prime, not a different fifth term at each prime. Consequently for every modulus the four other indices can be chosen in the centered form by CRT so the five-term sum matches the target modulo that modulus. This is a congruence result, not a global positive-integer representation. At fixed m the positive four-index packets are finite because the indices sum to 4m. With a bounded fifth slot and growing target, positivity forces m on at least the cube-root scale, and the next test must control integral points on the resulting cubic level surfaces inside the positive tetrahedral region. Brady's [sufficiently-large seven-octahedral theorem](https://arxiv.org/abs/1509.04316) does not assert this constrained five-slot representation.

Replay independently checked 281,223 finite-field triples at primes 3 through 43, all 279 fiber counts and smoothness flags, and the 3-power image sizes modulo 9, 27, and 81.
