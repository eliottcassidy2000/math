# Mixed-phase dark poles: one common period test and one anchor per phase

For a positive p-periodic mass profile, include the right Dirichlet boundary N in the set J of positions required to vanish (initial position 0 already vanishes). In each phase r mod p retain the first required position a_r. Let g be the gcd of all the integers (j−a_r)/p over j in J and j ≡ r mod p. If no phase repeats, set g=0.

Write D_t(λ) for the Dirichlet polynomial of the actual prefix [0,t], with D_1=1. The universally dark eigenvalues are exactly the roots of the gcd of the D_(a_r), together with D_(pg) if g>0. This needs **at most p nontrivial prefix polynomials**, irrespective of how many phases are mixed or how many times their marks repeat. If phase zero is absent there are at most p−1 anchors. If it is represented, its anchor and any pg test combine into a single test at p*gcd(g,a_0/p). Equivalently, include the automatic left endpoint 0 as the phase-zero representative in the first place, and omit its tautological check. [Cauchy's independent refinement](https://github.com/eliottcassidy2000/math/blob/62e48b632317004453aa213d0bed2028979b681b/research/cauchy-tournament-clock-mixed-phase-dark-pole-compression.md) arrives at the same bound. The polynomials here use the same physical mass origin, not a separate origin for each gap.

## Proof

Set x_0=0, x_1=1, and propagate τ x_(j+1)=(d−λ m_j)x_j−τ x_(j−1). Restoring the periodic mass at a free mark does not change this recurrence when the solution vanishes there. Let T_j carry (x_j,x_(j−1)) to (x_(j+1),x_j); M=T_p…T_1, B_r=T_r…T_1 with B_0=I, v=(1,0)^t. At j=ph+r, the state is B_r M^h v. The condition x_j=0 means M^h v belongs to the fixed line B_r^(-1) span(v).

Two required zeros at j and a_r therefore force M^((j−a_r)/p) to preserve span(v); this follows by multiplying the two vectors on that line by M^(−floor(a_r/p)). The exponents preserving this line form a subgroup of Z, since M is invertible. Hence the simultaneous condition on all within-phase differences is exactly that M^g preserve span(v), equivalent to x_(pg)=0. Conversely, this one return and the anchors reproduce every mark. For phase zero, x_a0=0 itself is a return to span(v), so Bezout combines the two return conditions. The initial recurrence gives x_t equal to D_t(λ)/τ^(t−1); the common-prefix zero condition, or the [Dirichlet block gluing criterion](https://github.com/eliottcassidy2000/math/blob/8eb8de9606eb33e3172320234d6baddcfa6c717c/research/tournament-clock-universal-dark-poles-common-block-spectrum.md), gives the asserted universally dark set. No assumption about diagonalizing the monodromy, rational rotation, or band endpoints is needed.

## Mixed-phase example and exact replay

For d=2, τ=1, masses (1,1,1/2), required positions J=(2,7,20,34), including N=34, the phase spacings 18 and 27 combine into a single 9-step return. Keep prefix lengths (2,7,9). At λ=2 the first values x_0 through x_10 are 0,1,0,−1,−1,1,1,0,−1,0,1, so all three tests pass. D_2=2−λ has no other root; exactly one dark pole survives although gcd(J)=1. [Euler's same-phase criterion](https://github.com/eliottcassidy2000/math/blob/2906e640d8c6f25100366df945973a364c372d2a/research/tournament-clock-periodic-dark-poles-repeated-off-grid-phase.md) uses one interval gcd for repeated marks of the same phase. This mixed-phase version combines all repeated phases in a single subgroup of returns.

The following replay checks the example and compares the two tests at exact rational parameters on a reproducible sample. Coefficients m_j below are doubled, and the integer parameter L stands for λ/2.
```python
from math import gcd
from random import Random
def anchors(p, J):
    a, g = {}, 0
    for j in sorted(J):
        b = a.setdefault(j % p, j)
        g = gcd(g, (j-b)//p)
    return list(a.values()) + ([p*g] if g else [])
def values(m2, L, n):
    x = [0, 1]
    for j in range(1, n):
        x.append((2-L*m2[(j-1)%len(m2)])*x[-1]-x[-2])
    return x
J = [2, 7, 20, 34]
assert anchors(3,J) == [2,7,9]
assert all(values([2,2,1],1,34)[j] == 0 for j in J)
rng = Random(146)
for p in range(1,9):
    for _ in range(600):
        J = [j for j in range(1,30) if rng.randrange(100)<36]+[30]
        m2 = [rng.randrange(1,5) for _ in range(p)]
        for L in range(-5,12):
            x = values(m2,L,30)
            assert all(x[j]==0 for j in J) == all(x[j]==0 for j in anchors(p,J))
```

Scope: exact finite path/tournament-clock spectral reconstruction, not a construction over Spec Z.
