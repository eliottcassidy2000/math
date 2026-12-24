# How the maximum multiplicity grows with the number of inverse descents

**PROVED here from the cited identities.** The reduced degree determines
the leading exponential scale of the largest Schubert coefficient once
the number of inverse descents tends to infinity. The two ingredients
are an exact optimization of the degree and a count of compatible
sequences that recovers their Schubert indices as well.

Use the supplied Defant and Long manuscripts and Long's grading.
For $n\ge3$ and $0\le d\le n-2$ consider all states $w$ starting with 1
and having $\operatorname{des}(w^{-1})=d$. Let $M_{n,d}$ be the largest
coefficient $c^w_{\sigma,\tau}(1)$ of a product of ordinary Schubert
polynomials in the reduced stationary weight. Let $A_{n,d}$ be the largest
$[q^b]c^w_{\sigma,\tau}(q)$ over those states, indices and grades.

Write $T_{n,d}$ for the sum of the $d$ largest entries of the list
$(h(n-h))_{2\le h\le n-1}$, counting equal entries separately. Put
$$
 E_{n,d}=T_{n,d}-\binom{d+1}{2}.
$$
Then $E_{n,d}$ is the **exact maximum reduced degree**, and uniformly
for $1\le d\le n-2$,
$$
 \log_2 A_{n,d}=E_{n,d}+O(n^2\log(d+1)),\qquad
 \log_2 M_{n,d}=E_{n,d}+O(n^2\log(d+1)).
 \tag{1}
$$
In particular if $d/n\to\delta\in[0,1]$, both logarithms divided by
$n^3$ tend to $\delta/4-\delta^3/12$. With unrestricted $d$ both maxima
are $2^{\binom n3+O(n^2\log n)}$. The state $(1,n,n-1,\ldots,2)$ alone
attains this logarithmic scale.

The error in (1) can dominate the main term at bounded $d$.
Combining the argument with the [explicit Littlewood–Richardson
construction](GRAM.md) gives, with absolute implied constants as
$n\to\infty$, **uniformly for $2\le d\le n-2$**,
$$
 \log_2 A_{n,d}=\Theta(dn^2),\qquad
 \log_2 M_{n,d}=\Theta(dn^2).
 \tag{2}
$$
For $d=0,1$ both maxima are 1 by Long's Theorems 1–2. The exact
coefficient maxima and the leading constants for fixed $d\ge2$ are
not determined here.

## Exact degree and the cost of consecutive heights

Let $H_1,\ldots,H_m$ be Long's nondecreasing rotation heights,
with each $h$ used at most $h-1$ times. Long (1) is homogeneous
in $x,u$ and gives reduced degree
$$
 E_w=\sum_{j=1}^m(c_j-f_j)=\sum_{j=1}^m(n-H_j).
$$
The moves carrying $n$ count the inverse descents by Long §4.
Split the move word just before each such move. An interval whose
first height is $b$ has length $b$, except that the final interval
can end early. Indeed $n$ moves to slot $n-b+1$ and then advances
one position in every rotation until it reaches the right end. Thus
the starting heights $b_1,\ldots,b_d$ are strictly increasing, since
$b_i$ cannot occur $b_i$ times. The empty word gives degree 0.

For a fixed list of starts, split it into maximal runs of consecutive
integers, with lengths $L$. We claim the exact maximum is
$$
 \sum_{i=1}^d b_i(n-b_i)-\sum_{\rm runs}\frac{L(L+1)}2 .
 \tag{3}
$$
Consider the $j$th interval of a run. The first $j$ intervals in
that run have total nominal length $S$ equal to the sum of their
starting heights. The capacity at heights from the first start in
the run through the current start is $S-j$. Therefore at least $j$
slots must use a higher height or be omitted. Every such slot lies
in the current interval, because earlier intervals end at heights
at most its start. Relative to assigning every nominal slot in an
interval its starting height, each excess or omission costs at least
one unit of degree. Summing these disjoint losses proves the upper bound.

For equality, at the $j$th start of a run, say $b$, take $b-j$
copies of $b$ and then $j$ copies of $b+1$. If $b=n-1$, omit the
last $j$ slots instead, each of cost 1. This is a valid word.
Indeed $b-j\ge1$, the preceding interval within the run has
already used exactly $j-1$ copies of $b$, and the $j$ copies of
$b+1$ fit its capacity even if the run now ends. This proves (3).

To optimize (3), set $y_i=b_i-i$ and $\mu=(n-d-1)/2$. The $y_i$ are
weakly increasing integers in $[1,n-d-1]$, constant exactly along
the runs. Expanding the squares gives
$$
\begin{aligned}
 \sum_i(b_i-n/2)^2+\sum_{\rm runs}\frac{L(L+1)}2
 &=\frac{d(d^2-1)}{12}+\frac{d(d+1)}2\\
 &\quad+\sum_i(y_i-\mu)^2+
          \sum_{i<j}\max(0,y_j-y_i-1).
\end{aligned}
$$
In fact the cross term in the squares is $\sum_{i<j}(y_j-y_i)$,
and the run penalty is $d$ plus the number of equal pairs. Taking
all $y_i$ equal to a nearest allowed integer to $\mu$ minimizes both
remaining terms. This gives $d$ consecutive centered starts, attaining
$T_{n,d}$ before the penalty. More generally all optimizing starts
are obtained by taking any nondecreasing sequence of nearest allowed
integers, as these differ by at most one. This proves the degree claim.

## Bounding the combined size of the Schubert basis at ones

Write $S_\pi=\mathfrak S_\pi(1^p)$ for indices with last descent at
most $p\ge1$, allowing arbitrary trailing fixed points. For $E\ge0$,
$$
 \sum_{\substack{\ell(\sigma)+\ell(\tau)=E\\
          \operatorname{lastdes}(\sigma),\operatorname{lastdes}(\tau)\le p}}
     S_\sigma S_\tau
 \ \le\ \binom{E+p(p+1)-1}{p(p+1)-1}.
 \tag{4}
$$
The point is that the ambient permutations can be much longer than $p$.

Use [Billey, Jockusch and Stanley, Theorem 1.1](https://sites.math.washington.edu/~billey/papers/bjs.pdf#page=3).
Each contribution to $S_\pi$ consists of a reduced word
$a_1,\ldots,a_\ell$ for $\pi$ and a weakly increasing sequence of
letters $i_j\in[1,p]$ with $i_j\le a_j$ and strict increase when
$a_j<a_{j+1}$. On a block of constant letter the swap indices
strictly decrease since consecutive equal generators cannot occur
in a reduced word.

Undo the reduced word from $\pi$ to the identity by swapping adjacent
positions. Each swap removes one inversion. The reversed blocks,
including empty ones, are indexed by $i=p,\ldots,1$. Within block $i$
the indices strictly increase and are at least $i$. Mark the entries
initially in positions $j=1,\ldots,p$, keeping their starting positions
as names. Each swap takes a marked entry one step right. Indeed the
unmarked tail is initially sorted, so no unmarked entry is the larger
member of an inverted pair. Swapping inverted adjacent entries never
creates a new inverted pair of values.

In each reversed block break the increasing swap indices into maximal
strings of consecutive indices. A string moves one marked entry right
by its length. Distinct strings use disjoint position intervals, so a
marked entry moves right in at most one string of the block. Record
the distance $u_{ij}$ moved right by mark $j$ in block $i$, zero if
none. Only $i\le j$ is needed because blocks with larger letters
cannot have touched position $j$ yet.

These triangular arrays determine the entire contribution, including
$\pi$. For each mark $j$, $\sum_i u_{ij}$ counts exactly its initial
inversions as larger member, hence is its Lehmer code entry, and all
tail codes vanish. Having reconstructed $\pi$, reconstruct each block
in turn. At the start of a block, the current position of each mark
with positive distance is the first swap index of its string. Their
order and lengths therefore give all the swaps. The blocks also
recover the compatible letters. For two factors the arrays have
$p(p+1)$ entries altogether, of total sum $E$. Counting weak
compositions proves (4).

## Mass from multiline queues

The inputs here are Defant's normalization (1), irreducibility and
multiline queue formula (22), together with Long's Theorem 1.
Set both alphabets equal to ones and compare with $x=\mathbf1,u=0$.
All jump rates double, so the stationary probabilities agree. The
normalizing weight of the identity gains the factor $2^{\binom n3}$.
Since $\deg\eta_w=\binom n3-E_w$, this gives the exact equality
$$
 F_w(1)\big|_{x=u=\mathbf1}
   =2^{E_w}\psi_w(\mathbf1,0)
   =2^{E_w}\#\operatorname{MLQ}(w).
 \tag{5}
$$
For the second equality specialize (22) at zero spectral parameters.
The count is positive by irreducibility and at most
$\prod_{j=1}^{n-1}\binom nj\le2^{n(n-1)}$ by ignoring the type.

All Schubert indices here have last descent at most $p=n-1$, since
only that many variables per alphabet occur, and all degrees sum to
$E_w$. The number of possible grades is at most $1+n^5$. Indeed in
Long (1) each numerator monomial from $B$ starts with at most
$\sum c_j\le mn$ units in the move variables. Weighting units in slot
$j$ by $j$, every transfer $z_i/z_j$ with $i<j$ lowers this weighted
sum by at least one. Removal through a $u$ factor also lowers it.
The final exponents required are $f_j\ge0$. Thus the grade is at most
$m^2 n\le n^5$ as $m\le\binom{n-1}{2}$. This degree bound survives
expansion in the Schubert basis.

Every ordinary Schubert polynomial evaluates at ones to a positive
integer. Use (4)–(5) on a degree-maximizing state for the lower bound,
then (5) and positivity on every state for the upper bound. With
$E=E_{n,d}$ and $K=n(n-1)$, we obtain
$$
 \frac{2^E}{(1+n^5)\binom{E+K-1}{K-1}}
     \ \le\ A_{n,d}\ \le\ M_{n,d}\ \le\ 2^{E+K}.
 \tag{6}
$$
In fact the lower and upper bounds hold state by state with $E_w$
in place of $E$ and the maxima restricted to that state.

Since $E\le dn^2/4$, the logarithm of the binomial is
$O(n^2\log(d+1))$ by $\binom{E+K}{K}\le(\mathrm e(1+E/K))^K$.
This proves (1). The square expansion in the degree argument gives
$E=dn^2/4-d(d^2-1)/12-d(d+1)/2+O(d)$, proving the asserted limit.
At $d=n-2$ all heights occur to full capacity, $E=\binom n3$, and
the unique state with these inverse descents is $(1,n,\ldots,2)$.
No larger degree is possible.

Finally $E\gg dn^2$ uniformly for sufficiently large $n$, so the
error in (1) is smaller than half the main term once $d$ exceeds
an absolute cutoff. Below that cutoff the explicit lower bound
[for each fixed $d\ge2$](GRAM.md) applies to finitely many values.
Taking the minimum of their positive constants proves (2).
