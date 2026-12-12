# Minimal tournament size for silencing the mixed cubic modulo a power of two

For \(M=2^k\ge2\), call a nontrivial regular tournament **\(M\)-silent** if every two-plus-one cubic probe vanishes modulo \(M\) when it is used as an inner child of an equal-size regular substitution. If its degree is \(d\) and \(c_{ij}\) is the number of common out-neighbors of distinct vertices, this means
\[
                            c_{ij}\equiv d\pmod M ,
\]
because a mixed normalized cubic coefficient is \(\pm(d-c_{ij})\). This extends the [binary idempotent case](https://github.com/eliottcassidy2000/math/commit/c2a6c3aa1e121b160254502d795df8e3a6322427) and the [abelian Cayley criterion](https://github.com/eliottcassidy2000/math/commit/4a86cba5edeca10c67891d3086947b49a6a40200).

**The least possible order is exactly \(4M-1\), and all minimizers are doubly regular.** In the other degree residue, \(d\equiv0\bmod M\), order at least \(8M+1\) is required. The lower bound on that other branch is not an existence assertion.

## An integer intersection bound

The common-out-neighborhood Gram matrix \(G=AA^\top\) has diagonal \(d\), row sum \(d^2\), and all entries congruent to \(d\bmod M\). Since \(n=2d+1\), \(d(d+1)\equiv0\bmod M\), so \(d\equiv0\) or \(-1\bmod M\).

For a pair of rows with intersection \(c\), let \(I\) be the common-neighbor set and \(Z\) the set missed by both. Then \(|I|=c,\ |Z|=c+1\), and the two row indicators sum to \(\mathbf1+\mathbf1_I-\mathbf1_Z\). Dotting with any row gives
\[
 \lvert N^+(v)\cap I\rvert-\lvert N^+(v)\cap Z\rvert
                         \equiv d\equiv c\pmod M .
\]
The left side lies in \([-c-1,c]\). If \(c<M/2\), the only possible value is \(c\), for every row. Summing over rows would give \(nc=-d\) by regularity, impossible. Thus \(c\ge M/2\) on every pair. The average of the distinct-pair common counts through any vertex is \((d-1)/2\).

If \(d\equiv-1\pmod M\), every \(c\) is at least \(M-1\), so \(d\ge2M-1\), with equality forcing all common counts exactly \(M-1\). This is doubly regularity. If \(d\equiv0\pmod M\), every \(c\) is at least \(M\), so \(d\ge3M\).

## Why \(d=3M\) is also impossible

At this proposed boundary, the only common counts are \(M,2M\): two distinct tournament rows have distinct neighborhoods, so \(c<d\). Let \(\Gamma\) indicate the larger common count. Then
\[
      AA^\top=M(2I+J+A_\Gamma),\qquad
      \deg_\Gamma=3M-3 .
\]
The adjacency \(A\) of a nontrivial regular tournament is invertible (its symmetric part is \(-I/2\) on the complement of constants and it acts by \(d\) on the constants). Thus the Gram is positive definite, and \(\Gamma\) has least adjacency eigenvalue strictly above \(-2\), by considering the display on the complement of constants. The regular graph classification (Corollary 2.3.22) says a connected regular graph of least eigenvalue greater than \(-2\) is a clique or an odd cycle; see [Cvetković–Rowlinson–Simić, *Spectral Generalizations of Line Graphs*](https://assets.cambridge.org/97805218/36630/excerpt/9780521836630_excerpt.pdf) and [Cvetković's root-system treatment](https://pure.tue.nl/ws/files/2115009/252915.pdf#page=85). Here degree \(3M-3\ge3\), so every component must be a clique of order \(3M-2\). But \(6M+1=2(3M-2)+5\), and \(3M-2\) does not divide 5 for a power of two \(M\ge2\). Contradiction. Hence \(d\ge4M\) in this residue branch.

## The minimum is attained at every precision, even at composite orders

Start with the skew Hadamard matrix of order two. If \(H+H^\top=2I\) and \(HH^\top=jI\), the block matrix
\[
        \begin{pmatrix}H&H\\-H^\top&H^\top\end{pmatrix}
\]
is skew Hadamard of order \(2j\), by direct block multiplication. Obtain order \(4M\), normalize its first row to all \(+1\) by conjugating with a diagonal sign matrix, and write \(H=I+S\). Delete the first row and column of the skew sign matrix \(S\) to obtain the tournament sign matrix \(S_0\). From \(S^2=-(4M-1)I\), the core has zero row sums and \(S_0S_0^\top=(4M-1)I-J\). Hence \(A=(S_0+J-I)/2\) has degree \(2M-1\) and common counts \(M-1\), as desired. No Mersenne primality hypothesis enters. In particular modulo four the minimal order is 15, where an abelian Cayley construction is impossible by the doubling-orbit criterion, but the skew-Hadamard core works.
