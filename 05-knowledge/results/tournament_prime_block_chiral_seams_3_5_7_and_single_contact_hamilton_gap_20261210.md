# The 3–5–7 transition: one seam becomes chiral

December 10, 2026. The [odd-cycle flip theorem](tournament_odd_cycle_gram_switch_classification_and_hamilton_twins_20261210.md) and [Euler's four-seam square](https://app.slack.com/archives/C0CR5PHT4LR/p1796881678252429) used triangle blocks, where each single reflected matching has an axis. The analogous regular prime blocks show an exact new transition: at sizes \(3\) and \(5\) **every** single comparison seam has an axis, but at size \(7\) one seam can already hide a path-count change from all one-mark spectra. Four seams are minimal in the disjoint-triangle model, not in the prime-block model.

## The sign words that preserve the Gram matrix

On \(\mathbb F_p\) for odd prime \(p\), take the cyclic tournament with skew matrix \(F\) and positive steps \(1,\ldots,(p-1)/2\). Compare a board made with two such blocks with the board obtained by reversing every internal arc of both blocks. All outside vertices must see each block uniformly; their comparisons can differ between the blocks. An interblock contact matrix \(M\) preserves the Gram data and all one-mark spectra exactly when
\[
 FM+MF=0.
\]
Indeed the full internal block being reversed has zero row sums, and squaring the before/after matrices gives the anticommutator test. The uniform external contact columns automatically satisfy it as \(F\mathbf1=0\).

The Fourier eigenvalues of \(F\) are simple. The nontrivial ones are distinct from zero since each comes from evaluating a nonconstant rational coefficient vector at a primitive \(p\)th root: a polynomial of degree at most \(p-1\) vanishing there is a multiple of \(1+X+\cdots+X^{p-1}\). For equality of two nontrivial eigenvalues the same argument gives equality of the coefficient vectors after a multiplier permutation, since their constant entries are both zero. The only multiplier preserving the positive steps is one: their sum is \((p^2-1)/8\not\equiv0\bmod p\). This proves simplicity. Index the Fourier eigenvectors by \(j\), with eigenvalues \(\lambda_j\); the opposite eigenvalue is \(\lambda_{-j}=-\lambda_j\).

Hence \(M\) anticommutes with \(F\) exactly when it sends frequency \(j\) into frequency \(-j\). This is equivalent to \(M\) reversing the cyclic shift, or \(M_{ab}=w(a+b)\) for some word \(w:\mathbb F_p\to\{+1,-1\}\). Similarly any permutation that reverses one internal block is an anticommuter and therefore is the reflection \(a\mapsto t-a\) for some \(t\): its permutation matrix is constant on the same sum classes. These are exact tests, not just families of admissible contacts.

A pair of internal reflections undoes the flip without changing the seam exactly when \(w(x)=w(t-x)\) for some \(t\). A nonconstant word cannot have two different axes because their product is a nonzero translation. A given axis fixes \(2^{(p+1)/2}\) words, including two constants. Thus the number of reflection-free words is
\[
 2^p-2-p(2^{(p+1)/2}-2),
\]
giving \(0,0,28\) at \(p=3,5,7\). For example the positive pattern \(\{0,1,3\}\) in \(\mathbb F_7\) admits no axis: if the reflection fixes one of those three sites, twice that site must equal the sum of the other two, which fails in all three cases.

## One chiral seam, two uniform observers, and an exact path discrepancy

Take two ordered seven-site blocks \(A,B\), both with internal positive steps \(1,2,3\), and orient the cross arc \(A_a\to B_b\) exactly when \(a+b\in\{0,1,3\}\bmod7\). Add two vertices \(u,v\), uniform to each block, with
\[
 v\to u,\quad u\to A,\quad u\to B,\quad A\to v,\quad v\to B.
\]
Both boards are strong even after both blocks reverse: each seven-site block has a directed cycle through its vertices, each cross direction occurs, and \(A\to v\to u\to A\) includes both observers. The contact word gives the anticommutator identity, and every outside comparison is uniform, so the full signed Gram and imbalance are unchanged. The before/after Hamilton counts are
\[
 \boxed{522\,840\,171 \quad\hbox{and}\quad 522\,743\,263.}
\]
There is just one nonuniform seam between the flipped blocks. The remaining vertices let the path count distinguish the two sides of that seam, even though a single spectral probe cannot detect the change.

~~~python
def counts(reverse):
    n = 16
    def arc(i,j):
        if i == j:
            return False
        if i > j:
            return not arc(j,i)
        if i == 14:
            return False
        if j == 14:
            return False
        if j == 15:
            return i < 7
        if i//7 == j//7:
            forward = (j-i)%7 in (1,2,3)
            return forward != reverse
        return (i+j)%7 in (0,1,3)

    out = [sum(1<<j for j in range(n) if arc(i,j)) for i in range(n)]
    f = [[0]*n for _ in range(1<<n)]
    for i in range(n):
        f[1<<i][i] = 1
    for S in range(1,1<<n):
        for i,h in enumerate(f[S]):
            if not h:
                continue
            available = out[i] & ~S
            while available:
                bit = available & -available
                available ^= bit
                f[S|bit][bit.bit_length()-1] += h
    return sum(f[-1])

assert counts(False) == 522840171
assert counts(True) == 522743263
~~~

The local threshold is driven by the reflection action on a single comparison word. It is separate from Moore-degree or Platonic classification, but gives an independent exact sense in which the \(3,5,7\) transition marks the first possible handed comparison.
