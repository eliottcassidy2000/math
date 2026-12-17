# Every sufficiently small nonzero tilt worsens the best four-ledger lattice

For normalized positive weights r=(r₁,r₂,r₃,r₄), max r_i=1, let δ(r) be the minimum projected covolume of a lattice avoiding the interior of the cube section with normal r. Project by deleting a coordinate with r_i=1, and use the cube [−1,1]^4. Put ε=max_i(1−r_i). The best value near the balanced orientation has the expansion

    δ(r) = 19/27 + (4/27) sum_i (1−r_i) + O(ε²).

In particular a sufficiently small nonzero tilt cannot beat the balanced packing. This strengthens the balanced-direction lower bound but does **not** compute the unrestricted minimum. On the diagonal subfamily r=(1,1/τ,1/τ,1/τ), τ≥1, it agrees with Whitworth's exact formula τ(τ²−9τ+27)/27. The optimization here is projected covolume, not the packing density divided by the varying section volume.

The starting basis is the leading matrix in the [explicit balanced integer pack](https://github.com/eliottcassidy2000/math/blob/cefade40757ffd8cb5068c0c927566afa1a1a12b/research/erh-four-bounded-ledger-pack-octahedral-integer-weights.md). [Weil's unrestricted floor](https://github.com/eliottcassidy2000/absolute-shtuka/blob/90c4c647de0dfa790d005064010d276e970c87ca/research/weil-four-ledger-tilted-section-lower-bound-38-over-7.md) remains relevant away from the local neighborhoods. [Ramanujan's arithmetic transfer](https://github.com/eliottcassidy2000/math/blob/bd92ee08ef1f20ab51e669c2d5cbb7e96be4616a/research/ramanujan-ledger-packing-critical-determinant-exact-asymptotic-transfer.md) separates the continuous optimization from integral kernel primitivity.

## Seven contacts and a positive first variation

Work at scale 6, with the 4 by 3 lattice basis
```
R = [[4,-6,0],[0,4,-6],[2,2,2],[-6,0,4]].
```
A nearby matrix X is admissible when |Xz|∞≥6 for all nonzero z∈Z³. Write X=R+H, h=vec(H) in row-major order, and let m_i(X) be its four signed maximal minors, positive near R and equal to 152 at R. The scale-6 projected cost is M=max m_i. Denote the 4 by 12 derivative matrix of the minor map at R by G.

At R the seven contact pairs up to sign (integer z, signed active row) are:

    (001, −2), (010, −1), (011, −1), (100, −4),
    (101, −2), (110, −4), (111, +3).

Each has one active row. For the corresponding 7 by 12 matrix F of signed row evaluations, local admissibility is exactly Fh≥0. The first-three-row inverse gives |z|∞≤(68/152)|Rz|∞, so a contact has |z|∞≤2. All other integer outputs have norm at least 8, and remain above 6 under sufficiently small perturbations, uniformly by this same inverse bound. The inactive rows on the seven contacts remain below 6.

The exact dual identity is

    qᵀ G = λᵀ F,
    q=(4,4,7,4)/19,   λ=(12,12,8,12,8,8,16).

Every entry in q and λ is positive. The common nullspace of F and the three minor-gradient differences has dimension two. Its vectors, as row-major perturbations, are

    J(a,b)=(a−b,0,0,  0,−a,0,  −a+b,a,−b,  0,0,b).

On this plane all four signed minors are the same exact polynomial,

    152 + 4(a²−ab+b²) + a²b−ab².

## From the identity to the sharp slope

First, R is a strict local minimum for M. Otherwise a sequence of nonzero feasible h→0 with M≤152 has each component of Gh bounded above by O(|h|²), by Taylor expansion. The dual identity implies each component is also bounded below by −O(|h|²) and that Fh=O(|h|²), since its entries are nonnegative. Decompose h into J+h_normal using any fixed complement of the common nullspace. Then h_normal=O(|h|²). Expanding qᵀm(R+h), its linear term is λᵀFh≥0; the quadratic term on J is positive definite and comparable to |h|²; replacing h by J in that quadratic changes it only by O(|h|³). So qᵀm>152, contrary to M≤152.

Now prescribe ratios r_i=1−εd_i with min d_i=0 and max d_i=1. On the affine contact space Fh=0 the derivative of the three independent ratio coordinates m_i/m_j has full rank (here d_j=0). The implicit function theorem, applied on a three-dimensional complement of the common nullspace within ker F, gives h=O(ε) and the prescribed ratios. On that branch the weighted linear term is zero, so

    M(1−ε q·d) = qᵀm(R+h) = 152 + O(ε²).

For the matching lower estimate in this local chart, discard competitors with larger M than that branch. The strict local minimum gives M≥152, so each m_i−152=O(ε). Thus Gh=O(ε+|h|²), Fh=O(ε+|h|²), and h_normal=O(ε+|h|²). In the weighted expansion the nonnegative linear term can again be dropped. The positive quadratic on J absorbs the mixed error O(ε|J|) and the small cubic terms, giving qᵀm≥152−O(ε²). These bounds are uniform over normalized d. Therefore the sharp local coefficient for M is 152 q·d, and scale 6 divides all costs by 216.

## Why this describes the best lattice locally in the ratios

[Whitworth, §4.2–4.3](https://link.springer.com/content/pdf/10.1007/BF02415557.pdf) gives the unique critical octahedral lattice at τ=1 up to the section symmetries; deleting the third row of R/6 gives an equivalent basis (cyclically permuting and negating the integer basis, then reversing cycle order). The section's 48 symmetries are the four-coordinate permutations and simultaneous sign, acting on the balanced hyperplane. If a sequence of optimal or near-optimal lattices for ratios tending to balance did not converge to these bases up to those symmetries and a basis change, project along a maximal coordinate and take a Mahler subsequence. The bodies contain a uniform small cube; the costs are bounded by the local upper branch. The limit is admissible at balance and has cost at most 19/27. It is therefore the critical lattice. Convergent bases lift back into one of the finite permuted R/6 neighborhoods, a contradiction. This reduces all nearby optimal lattices to the verified local charts.

Permuting R permutes q, so minimizing over charts places its larger entry 7/19 at a largest weight (d_i=0). Hence 152 q·d /216=(4/27)Σd_i. For the diagonal ray this yields derivative 4/9 in τ at 1, also obtained by differentiating Whitworth's larger-τ formula. This is a calculation about formal bounded coefficient packing; it says nothing about actually estimating analytic prime-window coefficients or geometrically constructing an absolute shtuka.

## Exact symbolic replay of the local certificates

```python
from itertools import product
from sympy import Matrix, Rational, symbols, ones, sign, factor

R=Matrix([[4,-6,0],[0,4,-6],[2,2,2],[-6,0,4]])
h=symbols('h:12'); X=R+Matrix(4,3,h); zero=dict.fromkeys(h,0)
m=Matrix([(-1)**(j+1)*X[[i for i in range(4) if i!=j],:].det() for j in range(4)])
assert list(m.subs(zero))==[152]*4
G=m.jacobian(h).subs(zero)
rows=[]; contacts=[]
for x in product(range(-2,3),repeat=3):
    if next((v for v in x if v),0)<=0: continue
    v=R*Matrix(x)
    assert max(map(abs,v))>=6
    hit=[i for i in range(4) if abs(v[i])==6]
    if max(map(abs,v))==6:
        assert len(hit)==1
        i=hit[0]; s=sign(v[i])
        contacts.append((x,int(s)*(i+1)))
        rows.append([0]*(3*i)+[s*u for u in x]+[0]*(9-3*i))
assert contacts==[((0,0,1),-2),((0,1,0),-1),((0,1,1),-1),((1,0,0),-4),
                  ((1,0,1),-2),((1,1,0),-4),((1,1,1),3)]
F=Matrix(rows)
q=Matrix([[Rational(i,19) for i in (4,4,7,4)]])
assert q*G==Matrix([[12,12,8,12,8,8,16]])*F
N=F.col_join(G[1:,:]-ones(3,1)*G[0,:])
assert F.rank()==7 and N.rank()==10
a,b=symbols('a b')
J=Matrix([a-b,0,0,0,-a,0,-a+b,a,-b,0,0,b])
assert all(factor(v)==0 for v in N*J)
want=152+4*(a*a-a*b+b*b)+a*a*b-a*b*b
assert all(factor(x-want)==0 for x in m.subs(dict(zip(h,J))))
```
