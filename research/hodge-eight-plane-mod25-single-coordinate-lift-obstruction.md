# Eight-plane certificate: a mod-25 obstruction to lifting simple mod-5 seeds

For the [pinned eight-plane target](https://github.com/hodge-computer/sextics/blob/83fbf5c9a0afe9136ce4f1ed324d085a2c899bd0/data/eight-plane-configuration/instance.rec), take q=1 and A=X₀³Y₀³. The [project discussion](https://github.com/hodge-computer/sextics/discussions/176) rules out characteristic-zero denominators below degree seven and treats some degree-seven subfamilies. This is a separate test for *lifting specific mod-five solutions at degree seven*. It does not exclude arbitrary degree-seven denominators, arbitrary mod-five numerators with the same denominator, or prove a certificate.

## The first lift

Write F_i=∂_i F. All coefficients of F are 5-integral and F≡Σ z_j⁶ (mod 5); this follows directly from the pinned record. Choose i among X₁,X₂,Y₁,Y₂, and S homogeneous quadratic, with Y-parity chosen so that F_i S is even. Work first over the 5-integral rationals. The denominator and numerator

    D_B=F_i S,    N_B=A S e_i

solve E1 exactly, where e_i is the standard coordinate vector. As ∂_i A=0, their E2 defect is −A S² F_ii. In characteristic five this defect vanishes: the second derivatives of the Fermat reduction are zero. The two polynomial equations are [the project's normalized E1 and E2](https://github.com/hodge-computer/sextics/blob/83fbf5c9a0afe9136ce4f1ed324d085a2c899bd0/docs/01-certificates.md#one-denominator-and-the-normalized-equations).

Now allow *arbitrary* first-order corrections D=D_B+5d, N=N_B+5n. Let J=(z_0⁵,…,z_5⁵) in F₅[z]. E1 implies A d=Σ_j z_j⁵ n_j mod 5, hence A d∈J. Since i is outside the support of A and derivatives of z_j⁵ vanish in characteristic five, also A ∂_i d∈J.

The E2 quotient must vanish modulo five: its product with the nonzero F mod 5 is zero. Thus after dividing the E2 defect by five, its residue has to be a multiple of F mod 5, hence zero modulo J. The linear terms in d,n are

    z_i⁵(S div(n)−n(S)) + A[d ∂_i S−S ∂_i d],

all of which vanish modulo J. Consequently any such lift **necessarily** satisfies

    A S² (F_ii/5) = 0 in F₅[z]/J.

This is a purely four-variable test after dividing out the monomial A via the colon ideal (J:A), then setting X₀=Y₀=0. The extra coefficients of S in (X₀,Y₀) are irrelevant to that reduced test. In this instance the reduced test passes **only for the zero restriction of S**, independently for all four positions i. For X₁ and X₂ this was 15,625 possible reduced quadratics per position, and for Y₁ and Y₂ it was 625 each. Thus every single-coordinate seed of this type with S nonzero on X₀=Y₀=0 fails already mod 25, even after allowing off-coordinate numerator corrections at the next digit. This includes, for example, i=X₁ and S=X₁², where a surviving monomial of the original obstruction has exponents (4,4,3,3,0,0) and coefficient 2 mod 5.

## Replay

Given the pinned instance.rec, the following direct coefficient computation tests the reduced obstruction, without numerical rank or a symbolic solver.

~~~python
from itertools import combinations_with_replacement, product
import re
from pathlib import Path

raw = Path("instance.rec").read_text().split("F: ", 1)[1].split("\nA:", 1)[0]
names = ("X0","X1","X2","Y0","Y1","Y2")
terms = []
for tok in re.split(r"(?=[+-])", re.sub(r"\s+", "", raw)):
    if not tok:
        continue
    left, _, den = tok.partition("/")
    coef, ex = 1, [0]*6
    for factor in re.split(r"(?<!\*)\*(?!\*)", left):
        if re.fullmatch(r"[+-]?\d+", factor):
            coef = int(factor)
        else:
            name, _, power = factor.partition("**")
            ex[names.index(name)] = int(power or 1)
    terms.append((coef * pow(int(den or 1), -1, 25) % 25, ex))
assert len(terms) == 236
assert sorted((tuple(e), c % 5) for c,e in terms if c % 5) == sorted(
    (tuple(6*(i==j) for j in range(6)),1) for i in range(6))

keep = (1,2,4,5)
for i in keep:
    G = []
    for c,e in terms:
        if e[0] or e[3] or e[i]<2:
            continue
        t = c*e[i]*(e[i]-1) % 25
        assert t % 5 == 0
        if t:
            G.append((tuple(e[j]-2*(j==i) for j in keep), t//5))
    basis = [tuple((j==u)+(j==v) for j in keep)
             for u,v in combinations_with_replacement(keep,2)
             if ((u>=3)+(v>=3)+(i>=3))%2 == 0]
    packets = []
    for j,k in combinations_with_replacement(range(len(basis)),2):
        packet = []
        for ex,c in G:
            f = tuple(basis[j][v]+basis[k][v]+ex[v] for v in range(4))
            if max(f)<5:
                packet.append((f,c*(1 if j==k else 2)))
        packets.append((j,k,packet))
    survivors = 0
    for s in product(range(5), repeat=len(basis)):
        out = {}
        for j,k,packet in packets:
            w = s[j]*s[k]
            if w:
                for f,c in packet:
                    out[f] = out.get(f,0)+w*c
        if all(v%5==0 for v in out.values()):
            assert not any(s)
            survivors += 1
    assert survivors == 1
~~~

The useful next step is to add a genuinely different mod-five numerator or search seeds supported on the marked coordinate ideal. Passing the displayed test would only clear a necessary part of the first lift.
