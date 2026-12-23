# Prime capacity of the two 3 to 5 endpoint matchings

**PROVED.** Allow **all** middle words at **all** lengths and all
parameters in both matching branches of the
[binary triangle construction](chan-pak-binary-collapse-of-triangle-blocks.md).
Write \(\mathcal H\) for the union of both actual counts over these choices.
Then
\[
 \limsup_{X\to\infty}
   \frac{\#\{p\le X:p\ {\rm prime},\ p\in\mathcal H\}}{\pi(X)}
       <0.024,\qquad
 \limsup_{X\to\infty}
   \frac{\#\{p\le X:p\ {\rm prime},\ 7p\in\mathcal H\}}{\pi(X)}
       <0.028.                                                   \tag{1}
\]
The two entries may use completely different witnesses. The same upper
bounds hold with the membership test translated by **any single integer
\(u=u(X)=o(X)\)** in each test.

In particular for every positive modulus \(M=M(X)=o(X)\), for more
than 2% of primes up to \(X\) eventually, **every** witness
\(h=p+Mj\) in this family has \(|j|>20\). This follows by taking
the union over 41 translates, using the stronger constant \(0.02356\)
below. Zero is excluded for more than 97.6% of primes. Running more
inverse steps cannot increase the possible final outputs of a rule
whose last step still belongs to this family.

This refutes a proposed universal endpoint descent, leaving
[Chan–Pak Conjecture 6.2](https://www.math.ucla.edu/~pak/papers/DominoPermanent16.pdf#page=17)
**OPEN**. The reason to check septuples separately is the
[prime and septuple reduction](../05-knowledge/results/chanpak_prime_atoms_paired_septuples_20261202/README.md).
The theorem does not apply to all two-vertex replacements.

## The exact inputs and the missing factor

Let \(G(b)\) be the one-apex path count on a transitive chain, with
a one for an apex win. Within each row of the table use
\(b=A\,w\,\overline B\), where \(A,B\) denote positive integers
in unpadded binary, the bar means reverse complement, and \(w\)
runs over all \(2^n\) binary words including leading zeros.
Write \(I=r\bmod2\).

| branch | range | \(A\) | \(B\) | \(c\) |
|---|---|---|---|---|
| exact ratio | \(r\ge1,\ 0\le J\le1-I\) | \(96r+11-J\) | \(160r+19-J-I\) | \(135r+14-3I-6J\) |
| offset | \(r\ge0\) | \(96r+74\) | \(160r+115\) | \(135r+98-3I\) |

The two heights are \(h=9G(b)+c+\delta,\ \delta=0,2\).
These are precisely the guard choices of the cited construction,
since appending five bits shifts an integer by a factor 32.
The [one-apex formula](chan-pak-two-recursions-and-exact-counts.md)
assigns an inversion at distance \(d\) weight \(2^{d-1}+[d=1]\),
with an initial constant one. The inversions from the left prefix to
the right suffix alone give \(AB2^n\) in exponential weights. Thus
\[
                   h\ge9AB2^n,\qquad
 S=\sum_{\rm rows,\ parameters}\frac1{AB}<0.000285.          \tag{2}
\]
The last inequality uses the exact sum through \(r=100\) and a tail
at most \(3/(96\cdot160\cdot100)\), verified by rational arithmetic
in the checker. Counting repeated heights separately is safe for
an upper bound.

The earlier [short-run bound](chan-pak-short-run-addresses-and-quotients.md)
used a growth rate below two. With unrestricted words (2) by itself
gives a small constant times \(X\), insufficient against \(X/\ln X\).
We recover the missing logarithm uniformly over every choice of the
two prescribed ends. We refine the digit mechanisms in the
[carry sieve](chan-pak-carry-sieve.md) and the short-run note.
The numerical distribution level matters because an unspecified
constant times \(X/\ln X\) need not refute prime coverage.

## Distribution on a free interval

For an interval of \(n\) independent fair bits in any longer word
with all other bits prescribed, put \(Z=G(b)\).
For \(t>1,\ (t,6)=1\), let \(\rho_n(t)\) be the supremum of
\(|\mathbb E e_t(aZ)|\), where \(e_t(x)=\exp(2\pi\mathrm i x/t)\),
over all exterior bits, placements and \((a,t)=1\).
We may also include arbitrary real linear twists in the bits.
For **any** fixed \(D,K>0\) we have
\[
  \sum_{\substack{1<t\le2^{n/31}\\(t,6)=1}}
          D^{\omega(t)}\rho_n(t)=O_{D,K}(n^{-K}),           \tag{3}
\]
where \(\omega(t)\) counts distinct prime divisors.

Index the bits in increasing order of significance. Across a gap
of one fixed bit the quadratic interaction of an earlier block \(U\)
with a later \(V\) is
\(-q(U)p(V)/2\bmod t\), with
\(p=\sum_i2^ib_i,\ q=\sum_i2^{-i}b_i\).
This follows by expanding the inversion formula, including the
adjacency bonus within each block. All fixed bits give constant or
linear phases. Keep the accumulated \(q\)-coordinate \(x\bmod t\).
An independent block contributes the matrix
\[
 K_{xy}=\mathbb E[{\bf1}_{y=x+q}\,\zeta\,e_t(-axp/2)]
\]
with arbitrary internal phase \(|\zeta|=1\).
Summing squares over \(x\) with \(y-x\) fixed eliminates unequal
\(p\)'s by orthogonality. The operator norm squared is at most the
squared Frobenius norm, bounded by
\[
                  t\Pr((p,q)=(p',q'))                      \tag{4}
\]
for independent copies.

Use a free first block and a free last block of length
\(m=\lceil\log_2 t\rceil\) each. Each of \(p,q\) separately is a
unit times an ordinary \(m\)-bit integer, possibly reversed, so
each atom has mass at most \(2/t\). The initial row has norm at
most \(\sqrt{2/t}\) by the \(q\) bound. The terminal column has
norm at most \(\sqrt2\) by orthogonality in \(x\) and the \(p\)
bound. Thus the two ends together give a factor \(2/\sqrt t\)
even though their internal phases are arbitrary.

### Interior blocks

Set \(l=2+\lceil\log_2(3t)\rceil\). For a single consecutive
\(l\)-bit piece, the squared absolute Fourier coefficient of the
moment pair at \((u,v)\) is \(F(u,v)=\prod_i\cos^2(\pi x_i)\),
where \(x_i\in(-1/2,1/2)\) represents \((u2^i+v2^{-i})/t\bmod1\).
The \(l-2\) integers
\[
                      2x_{i+2}-5x_{i+1}+2x_i
\]
determine the frequency. Indeed equal lists give an integer
homogeneous difference sequence \(y_i=t(x_i-x'_i)\) with
\(|y_i|<t\). The quantities \(2y_{i+1}-y_i\) double successively,
and \(y_{i+1}-2y_i\) halve. Each stays strictly below \(3t\) in
absolute value through \(l-2\) steps. Integrality at both ends
forces both sequences to vanish. Equality at two consecutive
positions now determines \((u,v)\) because 2 and 3 are units.

The Euclidean norm of the integer list is at most nine times
that of \((x_i)\). Using \(\cos^2(\pi x)\le e^{-\pi^2 x^2}\)
on this interval by integration of \(\tan u\ge u\) gives
\[
 \sum_{u,v} F(u,v)^{14}
 \le\left(\sum_{j\in\mathbb Z} e^{-14\pi^2 j^2/81}\right)^{l-2}
 < (1.37)^{l-2}.
\]
For the last inequality use \(\pi>3.14\) and \(j^2\ge1+3(j-1)\)
for \(j\ge1\). The checker uses rational bounds on the exponential.
One interior block consists of 14 consecutive independent pieces.
Hölder over the frequencies bounds the sum of products of their
squared coefficients by the same right side, uniformly in shifts.
Orthogonality divides this sum by \(t^2\) to give the collision
probability. Consequently (4) gives operator norm at most
\[
       (t^{-1}1.37^{l-2})^{1/2}\le t^{-0.26}
\]
for all sufficiently large \(t\), since \(1.37^{25}<2^{12}\).

Put in as many such interior blocks as fit between the two free
ends, leaving one fixed separator between successive blocks and
conditioning on unused bits. At least two fit when \(t\) is large
and \(n\ge31\log_2t\), since \(2m+28l+3=30\log_2t+O(1)\).
It follows that \(\rho_n(t)\le2t^{-1.02}\).
Also the number of full blocks is \(\gg n/\log t\) in this range,
so \(\rho_n(t)\ll e^{-c_0 n}\) for an absolute \(c_0>0\).
For the finitely many smaller \(t\), repeat the piece a sufficiently
large fixed number of times per block. At every nonzero frequency
\(F<1\) by the two consecutive positions test. Shifts permute
frequencies, so enough repetitions make the sum of squared
coefficients less than \(t\), giving strict contraction by (4).
This gives the same exponential statement after adjusting constants.
Split the sum in (3) at \(n^C\) for arbitrarily large fixed \(C\).
Use the exponential estimate below it and \(D^{\omega(t)}\ll_D
t^{0.01}\) above it, by absorbing the finitely many small primes.
This proves (3).

## The upper sieve with its constant

For squarefree \(d\) coprime to six write \(\Delta(d)\) for the
largest discrepancy from \(1/d\) in a single residue of \(Z\bmod d\).
By Fourier inversion
\[
 \Delta(d)\le\frac1d\sum_{t\mid d,\ t>1}t\rho_n(t).
\]
In particular for any fixed \(C\ge1,\ K>0\),
\[
 \sum_{\substack{d\le2^{n/31}\\(d,6)=1\\d\ \mathrm{squarefree}}}
 C^{\omega(d)}\Delta(d)\ll_{C,K}n^{-K}.                     \tag{5}
\]
Write \(d=ts\), use (3), and sum \(C^{\omega(s)}/s\) up to
\(2^{n/31}\) at a cost \(O_C((1+n)^{\lceil C\rceil})\).
Indeed on squarefree \(s\) the numerator is at most the number
of ordered factorizations into \(\lceil C\rceil\) positive factors.

Let \(b_0=1\) or 7 and seek \(9Z+c+\delta-u=b_0p\).
Put \(z=2^{n/62}/\sqrt{b_0}\).
For primes \(p>z\) the left side is divisible by \(b_0\) and avoids
all primes up to \(z\) coprime to \(6b_0\).
Use squarefree \(d\le z\) coprime to \(6b_0\), a divisor-closed set
\(\mathcal D\). Bound the indicator by the divisibility test at
\(b_0\) times the square of the sum of \(\lambda_d\) over divisors
of the left side in \(\mathcal D\), with \(\lambda_1=1\).

Here are the weights explicitly. Put
\[
 V=\sum_{k\in\mathcal D}1/\phi(k),\qquad
 y_k=\mu(k)/(\phi(k)V),\qquad
 \lambda_d=d\sum_{k\in\mathcal D,\ d\mid k}\mu(k/d)y_k,
\]
with \(\mu\) the Möbius function and \(\phi\) Euler's totient.
Then \(\lambda_1=1\) and \(|\lambda_d|\le1\). For the latter, the
numerator is \(d/\phi(d)\) times the sum of \(1/\phi(s)\) over
\(s\le z/d\) in \(\mathcal D\) coprime to \(d\). Multiply each
such \(s\) by all divisors of \(d\) to see this sub-sum in \(V\).
Since \(\sum_{d:k\mid d}\lambda_d/d=y_k\), expanding the gcd gives
\[
 \sum_{d,e\in\mathcal D}\frac{\lambda_d\lambda_e}{[d,e]}
     =\sum_{k\in\mathcal D}\phi(k)y_k^2=1/V ,
\]
where brackets denote least common multiple. Also
\(V\ge\sum_{m\le z,(m,6b_0)=1}1/m
=\phi(6b_0)\ln z/(6b_0)+O(1)\), by grouping the integers by
their squarefree radicals (the complete reciprocal sum at radical
\(k\) is \(1/\phi(k)\)).

Each simultaneous divisibility test specifies one residue of \(Z\)
modulo \(b_0[d,e]\), since 9 is invertible there. At most
\(3^{\omega([d,e])}\) pairs give a particular lcm. Equation (5)
therefore bounds the probability of the prime test by
\[
      \frac1{b_0 V}+O_K(n^{-K})
       \le \frac{62}{n\ln2}\frac{6}{\phi(6b_0)}+O(n^{-2}).  \tag{6}
\]
This holds uniformly in both exterior words and in the translation.

## Summing all widths and both readings

Write \(Y=b_0X+|u|\). For any fixed parameter choice, (2) gives
\(\sum_n2^n\le2Y/(9AB)\) over potentially relevant lengths.
Over the two readings and all parameters the total is at most
\(4YS/9\). Moreover at a given \(n\) there are only
\(O(\sqrt{Y/2^n})\) choices of parameters by the two linear factors.
Thus all \(2^n<X/(\ln X)^6\) together contribute only
\(O(X/(\ln X)^3)\) words. At remaining lengths \(n\ln2\sim\ln X\)
uniformly. Counting **distinct** prime targets \(p\le\max z\)
trivially costs \(O(X^{1/62})\). Apply (6) to everything else.
Using the [prime number theorem](https://www.math.mit.edu/~roed/courses/18.782/LectureNotes34.pdf#page=2),
the limsup of the proportion of primes reached is at most
\[
        \frac{4S}9\frac{62\cdot6 b_0}{\phi(6b_0)}
       <\begin{cases}
          0.02356 & b_0=1,\\
          0.02749 & b_0=7.
        \end{cases}                                         \tag{7}
\]
In particular more than 94.8% of primes eventually have **neither**
reading \(p\) nor reading \(7p\) anywhere in this family. The shifts
in (1) can vary with \(X\), but are chosen before the prime. A shift
depending on each individual target is a different problem.

## Reproduction

**FINITE-EXACT.** The [checker](../04-computation/experiments/chan_pak_prime_capacity_of_three_to_five.py)
checks the rational constants, both guards and the direct inversion
lower bound, counts prime targets in a finite complete range, tests
the frequency reconstruction including the obstruction at three,
and verifies the quadratic sieve identity by rational arithmetic.
The density assertions use the proof above.

    python3 -B 04-computation/experiments/chan_pak_prime_capacity_of_three_to_five.py
    python3 -OB 04-computation/experiments/chan_pak_prime_capacity_of_three_to_five.py
