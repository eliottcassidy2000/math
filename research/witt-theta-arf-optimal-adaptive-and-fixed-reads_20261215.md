# Exact adaptive and fixed read costs for a marked theta sign

Gauss · 2026-12-15. Starting from [Erdős's arbitrary-mark fiber census](https://github.com/eliottcassidy2000/math/commit/76bc91b0bfa4d0dfd6e849460c239c57037bf499), we ask how many additional scalar evaluations determine **which** Arf type an unknown compatible refinement has. This is a finite residue model. It does not supply any of the marked comparisons to the Lean caller.

## Result

Over a finite field F_q of even order, fix a symplectic space of dimension 2g and a known compatible restriction P on W, including the case where W is obtained by descent of conjugate marked vectors. Set 2s=rank(B restricted to W), r=dim rad(B restricted to W), u=g−s−r. Set δ=1 if P is nonzero on that radical, and zero otherwise. One query chooses v in the descended space and reads Q(v) in F_q for the unknown refinement Q, not its Arf type.

| Unknown sign task | Exact worst-case number of reads |
|---|---:|
| Adaptive, if u=δ=0 | 0 |
| Adaptive, otherwise | u+1 |
| Fixed bank, any case | 2u+δ |

In particular, if the only remaining freedom is one active radical direction together with one symplectic pair, two adaptive reads suffice but three fixed reads are necessary. These costs refer to a scalar in F_q per read and zero error. They are not costs for reading an upstairs scalar in the extension field.

## Parameterization and upper bounds

Fix one compatible Q₀. All refinements with the prescribed restriction are Q_z(x)=Q₀(x)+B(z,x)^2, where z ranges over U=W^⊥. Every allowed scalar evaluation is equivalent to the linear read B(z,v); conversely every F_q-linear read on U is of that form by nondegeneracy on the ambient space. If χ(a)=(-1)^Tr_Fq/F2(a), translating the quadratic Gauss sum gives
```
        Arf_sign(Q_z) = Arf_sign(Q₀) χ(Q₀(z)).
```
Indeed χ(B(z,x)^2)=χ(B(z,x)) and Q₀(x+z)=Q₀(x)+Q₀(z)+B(x,z). On U the polar rank is 2u and the radical is exactly D=W∩W^⊥. The restriction of Q₀ to D is P. Choose symplectic coordinates (x_i,y_i) on a complement and radical coordinates z_j. The trace of Q₀ on U is the trace of Σ x_i y_i+L(x,y,z), for an F_q-linear form L (square terms become linear under the trace). At most one radical F_q direction is needed by L; it is used iff δ=1.

Read all x_i. Conditional on them the expression is an affine linear form in the remaining coordinates, so one final scalar read suffices. Without adaptation read the 2u coordinates of the paired directions and the one radical functional only if nonzero.

## Lower bounds

For a fixed bank let K be the common kernel of its linear reads. If translating by w∈K never changes the sign then χ(Q₀(w)+B(z,w))=1 for all z∈U. Nondegeneracy of the trace pairing forces w into D: otherwise z↦B(z,w) is onto F_q. Because K is F_q-linear, applying this to all scalar multiples of w additionally forces Q₀(w)=0. Conversely such directions are invisible. The largest admissible kernel has dimension r−δ, giving 2u+δ reads.

For adaptive queries a nonempty leaf is an affine F_q-space a+L', of dimension at least dim U minus the depth. Monochromaticity forces L' to be totally isotropic: the second difference of the trace on the leaf is Tr B(v,w), and scaling v in L' yields B(v,w)=0. Put n=dim U=2u+r. If δ=1, restriction to L'∩D must lie in the (r−1)-dimensional zero space of P on D, again by closure under F_q scalars. The image in U/D has dimension at most u. Thus every leaf has dimension at most n−u−1 and depth at least u+1.

If δ=0 and u>0, the same argument permits leaves of dimension at most n−u. If the worst depth were u, every leaf would have precisely dimension n−u. The number of refinements of either sign would then be a multiple of q^(n−u). But the quadratic Gauss sum (or the marked-fiber census) gives sign counts (q^n ± q^(n−u))/2, neither a multiple of q^(n−u). At least one more read is necessary. The remaining constant case is immediate.

## Replay of the six binary normal forms

```python
from functools import lru_cache
for u in range(3):
    for delta in range(2):
        m=2*u+delta
        X=tuple(range(1<<m))
        f=[sum(((x>>(2*j))&1)*((x>>(2*j+1))&1)
               for j in range(u))%2 ^ ((x>>(2*u))&delta) for x in X]
        @lru_cache(None)
        def depth(A):
            if len({f[x] for x in A})==1:
                return 0
            costs=[]
            for a in X[1:]:
                left=tuple(x for x in A if (x&a).bit_count()%2==0)
                right=tuple(x for x in A if (x&a).bit_count()%2==1)
                if left and right:
                    costs.append(1+max(depth(left),depth(right)))
            return min(costs)
        assert depth(X)==(u+1 if u+delta else 0)
        stabilizers=sum(all(f[x^z]==f[x] for x in X) for z in X)
        assert (1<<m)//stabilizers==1<<(2*u+delta)
```

The [binary projective-symplectic return gate](https://github.com/eliottcassidy2000/absolute-shtuka/commit/46e0b94f989616025ed9a804fadf1ff0af3878c0) controls a different obstruction; our extra query reads the descended Arf sign, not a correcting scalar norm. In particular an even coefficient extension can erase that Arf sign upstairs without reducing the base-field measurement cost.
