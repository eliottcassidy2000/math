# Large Schubert multiplicities at a fixed number of inverse descents

**PROVED here from the cited identities.** For each fixed $d\ge2$, the largest
Schubert multiplicity among reduced ring TASEP weights on $n$ particles
with exactly $d$ inverse descents is $\exp(\Theta(n^2))$. The same growth
already occurs in a single grade of Long's polynomial. The proof realizes
a matrix of scalar products of Littlewood–Richardson coefficients within
one ring state. It gives explicit indices and a family of tableaux
witnessing the lower bound.

**CITED inputs.** Use the supplied Christopher D. Long manuscript dated
23 December 2026, §§1–4, with its conventions for the cyclic representative
starting at 1, suffix rotations $H_j$, flags $\lambda_j$, dominant index $C$,
operator $K_q$, and coefficients $c^w_{\sigma,\tau}(q)$ of $F_w(q)$.
At $q=1$ the polynomial is the reduced weight $\psi_w/\eta_w$ by
Long (1) and the supplied Colin Defant manuscript, Proposition 3.1.
We use ordinary Schubert polynomials $\mathfrak S$ indexed by permutations
with trailing fixed points allowed. For background see Macdonald,
[Notes on Schubert Polynomials, (4.2), (4.6)–(4.8)](https://math.soimeme.org/~arunram/Resources/NOSPC4SchubertPolynomials1.html)
for divided differences, direct products, dominant and Grassmannian
indices, and [Symmetric Functions and Hall Polynomials, second edition,
I (5.9), (5.12), (9.2)](https://math.berkeley.edu/~corteel/MATH249/macdonald.pdf)
for Schur functions on two alphabets, tableaux and the Littlewood–Richardson rule.

## A matrix of exact graded coefficients in one state

Take positive integers $r,D$ and put
$$
 t=r+D+1,\qquad a=t+1,\qquad h=t+D+1,\qquad k=a+t.
$$
For $n\ge h+D$ use the $k$ heights
$$
 H=(\underbrace{a,\ldots,a}_{t},a+1,
      \underbrace{h,\ldots,h}_{t}).
$$
The repetition limits hold even at $D=1$, when the last two heights
coincide and $h$ occurs $h-1$ times. Here $\lambda_j=0$ up to $a$ and
$\lambda_{a+s}=s$ for $1\le s\le t$. The rotations moving $n$ are
exactly the first and the $(a+1)$st. Indeed a move of height $b$ carrying
$n$ brings it back to the right end after $b-1$ more moves, since heights
are nondecreasing. By the argument opening Long §4, precisely these
moves increase the number of inverse descents, so the state $w$ has two.

Let $L,N$ be partitions of the same size fitting in the rectangle $D^r$.
Write $c^L_{\alpha\beta}$ for ordinary Littlewood–Richardson numbers.
There are indices $\sigma_L,\tau_N$ such that
$$
 \boxed{\displaystyle
 c^w_{\sigma_L,\tau_N}(q)
 = \sum_{\alpha,\beta} q^{|\beta|}
             c^L_{\alpha\beta} c^N_{\alpha\beta}.}
 \tag{1}
$$
Consequently each grade gives a positive semidefinite matrix on the
partitions of a fixed size in the rectangle. The degree-zero matrix is
the identity. Interchanging $\alpha,\beta$ gives reciprocity in degree
$|L|$. These conclusions concern this specified matrix of coefficients.

### Constructing the first index

Pad partitions by zeros. Let $\Lambda=(D^{h-t},L)$, which has at most
$t$ rows by the choice of $t$. This row bound is important for the
direct product below. Let $G$ have Lehmer code
$(\Lambda_t,\ldots,\Lambda_1,0,\ldots)$, so it fits in $S_{t+D}$,
and set
$$
 B=(h,h-1,\ldots,h-a+1,1,\ldots,h-a),\qquad V=B\times G .
$$
Here the product is block direct sum. Write $M_{i\to j}$ for taking
the entry in slot $i$ and reinserting it at $j$. Apply
$M_{h+s\to a+s}$ to $V$ in order $s=1,\ldots,t$, calling the result
$\rho$. Let $C$ have code $c_j=n-j+\lambda_j$ for $j\le k$ and zeros
afterwards. Put $\sigma_L=\rho C^{-1}$.

The inserted values $h+G(1),\ldots,h+G(t)$ are increasing new maxima,
so reversing each insertion removes inversions at every swap. The suffix
of $\rho$ after $k$ consists of the increasing unused part of $B$ followed
by the increasing tail of the shifted $G$. All entries beyond $n+t$
are fixed. The first $a$ positions of $C$ contain $n,\ldots,n-a+1$,
then the next $t$ contain $n+1,\ldots,n+t$, and the remaining numbers
are sorted. Thus $\operatorname{Inv}(\rho)\subseteq\operatorname{Inv}(C)$.
Long (4) gives $[\mathfrak S_{\sigma_L}(x)]F_w=K_q(\mathfrak S_\rho)$.

Let $Y_j=(y_1,\ldots,y_j)$. Write $D_{i,b}$ for the divided differences
$\partial_i,\ldots,\partial_{b-1}$ applied in that order. Let $P$ apply
$D_{a,a+1}$ first, then $D_{j,a}$ for $j=t,\ldots,1$. We obtain
$$
 [\mathfrak S_{\sigma_L}(x)]F_w(q)
   =\left.P R_L\right|_{y=u},\qquad
 R_L=\left(\prod_{i=1}^a y_i^{h-i}\right)s_\Lambda(Y_h,qY_t).
 \tag{2}
$$
To see the order of operations, start with Long's Lemmas 5–6. The
independent alphabet is $(Y_h,v_1,\ldots,v_t)$. In the monomial trace
term indexed by $\gamma\in\mathbb N^t$, the operators for $j=k,\ldots,a+1$
leave $y^\gamma$ untouched and undo the insertions. The result before
$P$ is $y^\gamma\mathfrak S_V(Y_h,v_1,\ldots,v_t)$. Since $P$ acts only
on $Y_h$, summing $q^{|\gamma|}[v^\gamma]$ places $qY_t$ in the final
$t$ slots **before** applying $P$. This is the mechanism of Long's
Lemma 8 with a different $V$. Now $\mathfrak S_B$ is the displayed
monomial and $\mathfrak S_{\mathrm{id}_h\times G}$ is the Schur factor
by Macdonald (4.6)–(4.8).

### Reading a single coefficient

Define $\xi_N$ by the code
$$
 b_i=\begin{cases}
 h-i+N_i & 1\le i\le t,\\
 D+h-a & i=a,\\
 D & a<i\le h,\\
 0 & i>h .
 \end{cases}
$$
To construct $\tau_N$, apply $M_{a\to a+1}$ to $\xi_N$ and then
$M_{j\to a}$ for $j=t,\ldots,1$. These are all descent swaps.
Indeed $b_a>D$, so the first swap leaves code $D$ in slot $a$.
The first $t$ codes strictly decrease and $b_t\ge h-t=D+1$.
Thus the first $a$ entries are now decreasing. Each successive move
takes the largest remaining entry past smaller ones. Consequently
$P\mathfrak S_{\xi_N}=\mathfrak S_{\tau_N}$. Divided differences act
injectively on surviving indices, so we need only the coefficient
of $\mathfrak S_{\xi_N}$ in $R_L$.

Take successive leading coefficients of $R_L$ in
$y_h,y_{h-1},\ldots,y_{t+1}$, in that order. A leading power in a
single letter of a Schur function equals the width of its diagram.
By symmetry make this letter the smallest. To attain the width, it
must fill the entire top row, leaving the Schur function for the rows
below. Here the first $h-t$ rows have width $D$, and the duplicated
letters involve only the first $t$ slots. The powers stripped are
therefore $b_h,\ldots,b_{t+1}$, leaving
$$
 \left(\prod_{i=1}^t y_i^{h-i}\right)s_L(Y_t,qY_t).
 \tag{3}
$$
Long's Lemma 4 makes this a coefficient-preserving operation on
precisely the Schubert indices with that code suffix. Indeed, among
indices with last descent at most $j$, stripping the largest occurring
$j$th code entry deletes that entry and keeps the previous ones.
Distinct indices attaining the maximum leave distinct codes, hence
independent leading coefficients. No cancellation can hide a larger
power, and induction handles all stripped letters.

Apply the longest divided difference on the first $t$ slots to (3).
The symmetric factors pull out and the staircase monomial maps to 1.
The result is $(y_1\cdots y_t)^{h-t}s_L(Y_t,qY_t)$. Under the same
operation the truncated code of $\xi_N$ maps to the Schur function
$s_{N+(h-t)^t}(Y_t)$ by Macdonald (4.8) and its proof. Again there is a
unique surviving preimage. Removing the common determinant power
reduces the desired coefficient to
$[s_N(Y_t)]s_L(Y_t,qY_t)$. Macdonald I (5.9) followed by ordinary Schur
multiplication gives (1). Specialization to $t$ letters loses no term
of the coefficient of $s_N$ because $\ell(N),\ell(L)\le r\le t$.

For instance $L=N=(2,1)$ gives $1+2q+2q^2+q^3$, by the two removable
corners and reciprocity. One inverse descent would force every
coefficient to be 0 or 1 by Long's Theorem 2.

## Many tableaux in a single grade

Take $D=5r-4$ and $L=N$ with $r$ rows. For $1\le i\le r$ set
$$
 L_i=5r-4i,\qquad \alpha_i=3(r-i),\qquad \beta_i=3(r-i)+1.
$$
We construct at least $3^{\binom{\lfloor r/2\rfloor}{2}}$
Littlewood–Richardson tableaux of shape $L/\alpha$ and content $\beta$.

Build each row in weakly increasing order. In the initial row-by-letter
matrix $A$, row $i$ contains one of each letter $j<i$, then
$2(r-i)+1$ copies of $i$. Its size is $2r-i=L_i-\alpha_i$ and column
$j$ of $A$ sums to $\beta_j$. In each block of rows $2p-1,2p$ and
letters $2s-1,2s$ with $1\le s<p\le\lfloor r/2\rfloor$, independently add
$$
 \varepsilon\begin{pmatrix}1&-1\\-1&1\end{pmatrix},
 \qquad \varepsilon\in\{-1,0,1\}.
$$
The blocks lie strictly below the diagonal, so counts stay nonnegative.
Row and column sums stay fixed. Every prefix of any row or column
changes by at most one since completed pairs contribute zero.

For the right-to-left reading word from the top down, the lattice
condition at row $i$ for letters $j,j+1$ with $j<i$ is
$$
 \sum_{p<i} A_{pj}\ \ge\ \sum_{p\le i} A_{p,j+1}.
$$
This is the worst prefix in that row because all $j+1$ precede the
$j$'s. The original slack is two. For column strictness, the last
position through letter $j$ in row $i$ must lie no farther right
than the last position through letter $j-1$ in row $i-1$, including
the indented cells. For $j<i$ this sufficient condition reads
$$
 \alpha_{i-1}+\sum_{s<j} A_{i-1,s}
 \ \ge\ \alpha_i+\sum_{s\le j} A_{i,s}.
$$
Its original slack is also two. Both inequalities survive the prefix
changes. The comparison at $j=i$ is $L_{i-1}\ge L_i$, and larger
letters supply no further constraint. Distinct choices yield distinct
tableaux, proving the count by Macdonald I (9.2).

The summand indexed by $(\alpha,\beta)$ in (1) is a square. Hence for
every $n\ge h+D=16r-10$ the constructed two-descent state satisfies
$$
 [q^{r(3r-1)/2}]\, c^w_{\sigma_L,\tau_L}(q)
 \ \ge\ 9^{\binom{\lfloor r/2\rfloor}{2}} .
 \tag{4}
$$

## More inverse descents without losing the coefficient

For $d\ge2$ and $n\ge h+D+d-2$, append to the original word the $d-2$
successive heights $h+D,\ldots,h+D+d-3$, each $H$ repeated $H-1$
times. Each block adds exactly one inverse descent. Its suffix strictly
enlarges the previous one and still contains $n$, with an untouched
smaller letter at its left end. In $H-1$ rotations all entries except
that initial leftmost one are moved once, including $n$.

Recompute $C$ and the flags for the longer word, keeping $V$ and the
first $k$ insertions unchanged. At every later $j$ insert by
$M_{p_j\to j}$ with $p_j=H_j+\lambda_j$. The tail was increasing
after $k$ and stays increasing after each insertion. At every strict
increase of $\lambda$ after $k$, the selected position is greater
than $h+D+t$ and all previous selection positions, so supplies a new
maximum. All positions after $n+\lambda_m$ remain fixed, with $m$ the
new word length. This gives inversion containment by the description
of $C$ in Long's Lemma 7. Explicitly, $C$ selects a new maximum at
each flag increase and a new minimum otherwise, with every prefix
entry above the initial $c_m$ tail entries. The extended first index
is again $\rho C^{-1}$.

Now integrate the appended variables in reverse order in $K_q$.
At every step the $j$th code is $p_j-j=f_j$. Only the leading
coefficient can contribute since all other factors after $z_j^{-f_j}$
have nonpositive powers of $z_j$ and constant term 1. Long's Lemma 4
undoes that insertion exactly. This returns (2) with unchanged $P$
and $\tau_N$, proving (1) and (4) for the extended state too.

## Matching order of growth

For a state with $d$ inverse descents the moves of $n$ divide the word
into $d$ intervals of length at most $n-1$ by the return time argument
above. Thus $m\le d(n-1)$. By Long's positivity, every individual
graded coefficient is at most its value at $q=1$, which is at most
$F_w(1)$ evaluated at $x_i=u_i=1$. Indeed each ordinary Schubert
polynomial has positive integer value there.

In Long (1) at $q=1$ cancel the return factors before taking absolute
values. The product $B$ has $\sum c_j\le mn$ binomials and the remaining
Vandermonde numerator has $\sum(j-1-\lambda_j)\le mn$ binomials by
$f_j\ge0$. At most $mn$ geometric factors remain. Their exponents sum
to at most $\sum c_j$ by total degree balance in the move variables,
since the ratios $z_i/z_j$ have total degree zero. Stars and bars
therefore bounds the absolute term count by
$$
 2^{2mn}\binom{2mn}{mn}\ \le\ 2^{4mn}\ \le\ 2^{4dn(n-1)} .
$$
For each fixed $d\ge2$ take $r=\lfloor(n-d+12)/16\rfloor$ in (4)
when positive. The two bounds prove $\exp(\Theta(n^2))$ for the
maximum in one grade and for the maximum at $q=1$. The leading constants for fixed $d$ remain open here.
[Degree and mass bounds](MAXIMUM.md) give the leading term when $d$ grows.
