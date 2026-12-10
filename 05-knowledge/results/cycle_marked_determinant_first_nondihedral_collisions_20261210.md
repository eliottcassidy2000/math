# A non-complement marked cycle collision first occurs at C₁₅

Dec 10, 2026. This answers the challenge posed after [Littlewood's C₁₃ graph-spectrum separator](https://github.com/eliottcassidy2000/math/commit/1473f5253256ffc6590668887a095e0d90f337a8). [Gauss independently found and proved](https://github.com/eliottcassidy2000/math/commit/df3d4f409af5b6d28d1b92e62743df0b383e8a1d) that for ordinary simple cycles, the first size admitting two non-dihedral masks with identical entire
\[
  D_U(x,t)=\det(xI-A(C_n)+t\,\operatorname{diag}(1_U))
\]
is **12**. Here the new refinements are that the first size is **15** if one also excludes equivalence under complement, and that a parametric six-gap identity produces the examples. Consequently there really are two masks no identical fixed rooted attachment can distinguish by adjacency spectra.

| Size | First example masks (indices start at 0) | Complement-related? |
|---:|:---|:---|
| 12 | {0,2,3,6,7,9}, {0,1,4,6,7,9} | Yes |
| 15 | {0,2,3,7,8,11}, {0,1,5,7,8,11} | No |

These examples have six marks. At 15 their complements would have nine marks. In both cases the ordered gap words are not equivalent under cyclic shifts or reversals.

## An infinite six-mark family

For positive integers \(a,b,c\) with \(d=b+c-a>0\), take the two cyclic gap words
\[
  (a,b,c,b,d,c),\qquad (b,c,a,b,d,c).
\]
They always give equal full marked determinants (some parameters give dihedrally equivalent masks). The displayed examples are \((a,b,c,d)=(2,1,3,2)\) and \((2,1,4,3)\). Multiplying all gaps of the latter by any positive integer gives non-dihedral examples at every multiple of 15, since an equivalence of the scaled masks would descend to the original one.

Here is an exact proof of the identity. Put
\[
 X=\begin{pmatrix}x&-1\\1&0\end{pmatrix},\quad
 Y=\begin{pmatrix}x+t&-1\\1&0\end{pmatrix},\quad Z=X^{-1}Y.
\]
The trace of the product of the \(n\) letter matrices is \(D_U+2\), by the cyclic continuant recurrence. Grouping a mark with its preceding blank run produces \(\operatorname{tr}\prod_i X^{g_i}Z\), with a cyclic reversal of the gap convention if one multiplies from the other end. The two products have equal trace in either convention.

In fact diagonalize a generic invertible \(X=\operatorname{diag}(\lambda,\mu)\) and leave \(Z\) arbitrary. The trace expands over the 64 binary choices of state at the six factors. For a choice with plus set \(I\), put \(h=|I|\), let \(j\) be the number of transitions from plus to minus, and let \(w=\sum_{i\in I}g_i\). Its contribution is
\[
  \lambda^w\mu^{n-w}
    Z_{++}^{h-j}Z_{--}^{6-h-j}(Z_{+-}Z_{-+})^j.
\]
The multisets of \((h,j,w)\), with \(w\) treated as an integer coefficient vector in \((a,b,c)\), are identical for the two words. The short exhaustive certificate for that exact identity is in the replay. Since \(X\) with distinct eigenvalues is dense, the identity holds for all invertible \(X\), including the transfer matrix above. Attachment invariance follows by the rooted Schur complement as in Littlewood's note, or simply substituting the common rational root readout for \(t\).

## Minimality census and replay

Enumerate the dihedral mask orbits on \(3\le n\le15\). One modular evaluation is a safe inequality filter: equal polynomials always agree there. Any candidate equality is then compared as a full integer polynomial, not asserted from hashes. Orbit counts from \(3\) to \(15\) are \(4,6,8,13,18,30,46,78,126,224,380,687,1224\). There are no pairs up through 11, one each at 12 and 14 (both complement-related), none at 13, and four at 15 (all non-complement). The replay certifies the counts and the family without probability.

```python
from collections import Counter, defaultdict

def orbit(m,n):
    out=set()
    a=m
    b=int(f"{m:0{n}b}"[::-1],2)
    for _ in range(n):
        out.update((a,b))
        a=(a>>1)|((a&1)<<(n-1))
        b=(b>>1)|((b&1)<<(n-1))
    return out

def circ(m,n,x,t,mod=None):
    a,b,c,d=1,0,0,1
    for i in range(n):
        z=x+t*((m>>i)&1)
        a,b,c,d=z*a-c,z*b-d,a,b
        if mod: a,b,c,d=(v%mod for v in (a,b,c,d))
    return (a+d-2)%mod if mod else a+d-2

def polynomial(m,n):
    # Kronecker substitution with balanced digits. Every coefficient is
    # bounded by 2^(2n+2): choose a marked subset and a matching of the
    # surviving cycle or paths, with at most 2 orientations of the full cycle.
    B=2**(2*n+4)
    return circ(m,n,B,B**(n+1))

for n,want in enumerate([0]*9+[1,0,1,4],3):
    unused=set(range(1<<n))
    banks=defaultdict(list)
    hits=[]
    while unused:
        a=min(unused)
        unused.difference_update(orbit(a,n))
        key=circ(a,n,7,11,1000000007)
        for b in banks[key]:
            if polynomial(a,n)==polynomial(b,n): hits.append((b,a))
        banks[key].append(a)
    assert len(hits)==want
    assert all((b not in orbit(((1<<n)-1)^a,n))==(n==15) for a,b in hits)

g=[(1,0,0),(0,1,0),(0,0,1),(0,1,0),(-1,1,1),(0,0,1)]
def sig(gs):
    C=Counter()
    for m in range(64):
        i=[j for j in range(6) if (m>>j)&1]
        j=sum(not ((m>>((v+1)%6))&1) for v in i)
        w=tuple(sum(gs[v][k] for v in i) for k in range(3))
        C[len(i),j,w]+=1
    return C
assert sig(g)==sig([g[i] for i in (1,2,0,3,4,5)])
```

For the exact comparison, the base \(B\) gives a distinct digit for each monomial \(x^it^j\) since \(0\le i\le n\). The difference of two coefficient vectors has all entries of magnitude less than \(B/2\), so its highest nonzero digit dominates the sum of all lower ones. The substitution is injective on these bounded polynomials.

## Archive transfers

- [Homometric replica bridges](https://github.com/eliottcassidy2000/math/commit/9d8a2ee20f739c6111a89cc85efd0a40d9bf7aab) suggested retaining all marked interactions rather than taking equal Fourier power as evidence for determinant equality.
- [Ostrowski continuants and wrap-gap changes](https://github.com/eliottcassidy2000/math/commit/795fd851da08acb156b2f442b07cd959f4a930e5) suggested using the six cyclic gaps instead of a vertex-origin label.
- [Collatz reversal-invariant cyclic block sums](https://github.com/eliottcassidy2000/math/commit/b37902bfa1ce1c6326f8c0dd96ac1036fc0f3028) suggested testing a weighted multiset of cyclic subsets, recording the transition count rather than only their lengths.
