# Five parents: three heavy parents are insufficient

**PROVED with finite-exact cases.** At a square clock $p^2$ for a prime $p\ge7$, suppose $p+1$ unit speeds cover all primitive times at threshold $1/(2p)$ without containing a full parent. If exactly five signed parents occur, at least four have multiplicity at least two. With four such **heavy** parents the largest possible prime is at most $317$, and with five it is at most $293$. These last bounds test only the parent shifts. The displayed witnesses at the cutoffs realize those shifts; no covering child assignment is inferred.

Let $m=(p-1)/2$. The [heavy-shift bound](HEAVY.md) gives at most $K=5!/s!$ distinct relative shift vectors of the heavy parents when $s$ singletons occur. For two heavy parents its stronger bound is $2s+2=8$. Normalizing any heavy parent to 1, their joint shifts correspond bijectively to the ordinary integer directions
$$
      (y,[g_2y]_p,\ldots,[g_hy]_p),\qquad 1\le y\le m,
$$
where the brackets give centered residues. Indeed equality of vectors of shifts is equality of every projected direction by the two-parent calculation. A direction occurs exactly once among primitive vectors: dividing by any common divisor preserves all modular relations and stays in the half-box. Every projected pair has at most as many directions as the full tuple. The determinant bound in [the height replay](four_height_replay.py) makes the universe finite, $p\le2K(K-1)+1$.

**FINITE-EXACT.** A pair of height at most 8 occurs only up through $p=29$, inside the [exhaustive range through 61](SQUARE.md). For three heavy parents $K=60$, and the last prime admitting even a single qualifying pair is $233$. For four or five heavy parents $K=120$, and this preliminary pair cap is $467$. Within those bounds the replay counts the joint rays. Below are the largest primes **admitted by the joint-height test**, together with witnesses.

| Heavy parents | Required height bound | Last admitted prime | Normalized parent witnesses | Joint height |
|---:|---:|---:|---|---:|
| 3 | 60 | 173 | $1,2,3$ | 59 |
| 4 | 120 | 317 | $1,2,3,4$ | 120 |
| 5 | 120 | 293 | $1,2,3,4,5$ | 118 |

For each prime $q\le m$ and parent $g$, record the numerators $y$ with $q\mid y$ and $q\mid[gy]_p$. Intersect these sets over all chosen parents at each $q$, then take the union over $q$. Its complement contains exactly the primitive joint vectors. Adding parents can only increase the count of these vectors, so an incomplete tuple exceeding the bound needs no extensions. Decreasing-prime search stops at the first attaining tuple.

The subsequent [support census](FIVE-SUPPORT.md) and [multiplicity test](FIVE-COUNTS.md) exclude actual covers throughout both remaining ranges.

## The collision budget as a Fourier inequality

It remains to rule out three heavy parents at $67\le p\le233$. Let their multiplicities be $n_1,n_2,n_3\ge2$, totaling $p-1$, and write $S_i\subset\mathbb F_p$ for the three child-digit sets. Retain the digit coordinate
$$
      Q(x)=(x^{p-1}-1)/p \pmod p
$$
of an integer unit, well-defined on signed units modulo $p^2$. It is additive on products, and $Q(1+pt)=-t\bmod p$, so it bijects the children of every parent with $\mathbb F_p$. Let $a(u)\in\{1,\ldots,m\}$ be the positive signed representative of a parent $u$. At a fixed time parent $y$ the number of hits from the heavy parents at digit $j$ is
$$
      c_y(j)=\sum_{i=1}^3 1_{S_i}\bigl(Q(a(g_i y))-j\bigr).
$$
The remaining two speeds are singletons. In each time parent all $p+1$ speeds together have precisely one double hit and all other hits single. The $p-1$ heavy tokens therefore produce at most one double, giving $\sum_j c_y(j)^2\le p+1$. Their centered squared norm is at most
$$
        p+1-(p-1)^2/p=3-1/p.
$$

Put $e_p(z)=\exp(2\pi iz/p)$. For nonzero $t$, the matrix $M_t$ with time parents as rows and heavy parents as columns has entries $e_p(t Q(a(g_i y)))$. Fourier transformation of the displayed formula for $c_y$ gives $M_t$ acting on the conjugates of $\widehat{1_{S_i}}(t)=\sum_{s\in S_i}e_p(ts)$. If all eigenvalues of $M_t^*M_t/m$ exceed $d$ at all nonzero frequencies, Parseval consequently forces
$$
         d E \le 3-1/p,\qquad E=\sum_i n_i(1-n_i/p).
$$
For all the primes in this finite universe $T(m)\ge8$. The replay checks that at least seven different primes have a power in $(m/2,m]$ and are therefore compulsory in the [prime replacement test](SQUARE.md). Each occupied parent has at most $p+1-T(m)\le p-7$ speeds. Under that cap and the lower bounds of two, the maximum squared sum of the multiplicities is achieved at $p-7,4,2$. Consequently
$$
            E\ge13-69/p>12-4/p \quad(p\ge67).
$$
Thus a spectral lower bound $d=1/4$ suffices.

## Exact spectral check and its single exception

**FINITE-EXACT.** Over all 33 primes $67\le p\le233$, all 31,628 triples up to common multiplication of parents, and all nonzero digit characters, the normalized Gram matrix has eigenvalues greater than $1/4$ with one exception up to conjugating the character. At $p=71$ the normalized triple $1,32,30$ has eigenvalues greater than $1/5$ at $t=\pm7$ and greater than $3/10$ at its other nonzero frequencies. The replay proves the lower bounds directly; it need not recover approximate eigenvalues.

This last triple is also impossible. If $E\ge15$, the $1/5$ bound already contradicts the upper energy budget. Otherwise the largest multiplicity is at least $63$: with maximum $62$ the maximal squared sum is $62^2+6^2+2^2$, which gives $E>15$. The upper bound on the largest multiplicity is $64$. At a nonzero frequency, the absolute Fourier coefficient of a child set of size $n$ is bounded by $\min(n,p-n)$, by also using its complement. The total input energy at $t=\pm7$, including the $1/p$ Parseval normalization, is therefore at most $2(8^2+5^2+2^2)/71=186/71$. The output energy divided by $m$ is strictly greater than
$$
       \frac3{10}\left(13-\frac{69}{71}\right)
        -\frac1{10}\frac{186}{71} > 3-\frac1{71}.
$$
This completes the three-heavy exclusion. A five-parent cover with just one heavy parent would need the other four masks to repair a missing child, hence $T(m)\le4$. For $p\ge67$ one has $m\ge33$. The upper half contains three consecutive odd integers $u,u+2,u+4$. They are pairwise coprime since their differences are two or four. The unique power of two in the upper half is coprime to all three. Each then requires a different prime, so $T(m)\ge5$. The small primes were already exhausted. Two heavy parents were excluded by the height-eight test above.

For reproducibility, enumerate the signed parent group cyclically and normalize one member of a triple to index zero, keeping one translated representative. The Gram entry on indices $i,j$ depends on $j-i$. For each root of unity the replay uses real and imaginary Taylor polynomials through degree 16, with a rational enclosure of $\pi$ from Machin's identity and alternating arctangent series. After scaling by $10^4$ and rounding, each component error is less than one scaled unit. Hence the normalized Hermitian matrix error in operator norm is at most $4/10^4$ by its maximal row sum. The program subtracts the requested floor plus $6/10^4$ on the diagonal and tests the leading principal minors by integer arithmetic. Conjugate characters share eigenvalues. In total it tests 2,819,169 three-by-three Hermitian determinants.

Run `python3 -B five_gram_replay.py` here. [Replay](five_gram_replay.py)
