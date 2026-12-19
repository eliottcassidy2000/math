# Consecutive prime packets with growing integer separation after folding

**PROVED using the cited prime-distribution estimate and Maynard's theorem.**
The [orientation packets](gilbreath-orientation-prime-packets.md)
force a disagreement at shallow entrance depths. The
[separated triangles](gilbreath_all_hot_short_interval_packets_uniform_height_and_modulus.md)
work at fixed depth. We obtain growing depth and large absolute
separation on the *same* consecutive primes. The statement allows
the selection of a subtuple after the primes are known.

Fix
\[
  7/12<\tau<1,\qquad 0<\beta<\gamma<1,\qquad 0<\eta<1.
\]
Write \(L=\log X,\ J=\log L,\ R=2^{\lfloor\beta\log_2 L\rfloor}\).
There exist positive constants \(c,C\) such that for all sufficiently
large \(X\) and any \(2\le m\le cJ\), the interval
\([X,X+X^\tau]\) contains at least
\[
                         X^\tau \exp(-L^\eta)                     \tag{1}
\]
pairwise disjoint packets of \(m\) **consecutive actual primes**.
Each has diameter at most \(L^\gamma\), every prime is 7 modulo 30,
and all primes of the packet agree modulo \(30R\).

Take any ordered list of \(r\) distinct members of a packet,
\(2\le r\le m\). The order can be arbitrary. Form the adjacent
absolute differences of the labels, halve them, then continue by
adjacent absolute differences. Each cell below the labels is indexed
by an interval \([i,j]\) of list positions with \(i<j\).
Every such cell is divisible by \(15R\). There are exceptional right
positions and exceptional left positions, at most
\[
                          \left\lfloor C r m/J\right\rfloor        \tag{2}
\]
of each kind, such that the cells whose right and left positions
both avoid the respective exceptions are **positive and pairwise
distinct**. Thus they are at least \(15R\) and separated from one
another by at least \(15R\). The exceptions are taken after computing
a triangle and can depend on the ordered list. The recomputed triangle
on any other list has its own guarantee.

* With \(m\le c_0\sqrt J\) for small enough \(c_0>0\), there are
  **no exceptions** anywhere, even comparing different depths in
  any one recomputed triangle.
* For any fixed \(\epsilon>0\), with \(m\le c_\epsilon J\) the
  exceptional fraction on each side is at most \(\epsilon\) for
  every list. On each depth with \(w\) entries, at least
  \(w-2\lfloor Crm/J\rfloor\) are retained. Each of the first
  \(\lfloor r/2\rfloor\) difference rows thus retains all but at
  most a \(4\epsilon\) fraction. This gives a quantitative version
  of the multiple-window principle in
  [growing-depth local gcd, §3](gilbreath-growing-depth-local-gcd.md).
  The last few rows may have no retained cells in this regime.

In particular this is an unscaled integer statement about consecutive
primes. It does not require recovering a common odd dilation from an
almost-prime example.

## A set of offsets robust to the sieve's choice of primes

Let \(a=\gamma-\beta>0\) and choose \(k=\lceil\exp(A m)\rceil\) with
\(A\) a sufficiently large constant depending on \(\tau\), fixed
in the next section. Choose \(c\) sufficiently small that
\[
 k\le L^\delta,\qquad
 0<\delta<\min(a/8,(1-\gamma)/8,\eta/8,1/16),\qquad
 2^m\le L^{a/8}.
\]
We work in the pool of primes \(b\in[L^a/100,L^a/60]\). Its size
\(M\gg L^a/J\) follows from the prime number theorem. We use prime
offset parameters only to guarantee admissibility. Their common
factor in the actual labels will be \(30R\).

For an ordered tuple of pool elements, compute its ordinary absolute
difference triangle **without** halving. At the arrival of a new
right endpoint, call it bad if any of the new cells below the labels
is zero or equals any previously computed cell below the labels
ending strictly earlier. We do not count equalities between two
new cells in this definition.

Given the preceding entries, a depth-\(d\) new cell is a composition
of \(d\) integer folds \(x\mapsto |x-b'|\) with known centers,
applied to the incoming label. It has at most \(2^d\) inverse choices
for any exact output. Thus there are at most
\[
                  B=2m^3 2^m
\]
pool choices that could make the arriving endpoint bad, by summing
over all new cells and all old targets including zero. In particular
\(B/M\le L^{-a/2}\) for large \(X\).

Take a uniformly random \(k\)-element subset of the pool. For
integers \(1\le e\le r\le m\), the expected number of ordered
\(r\)-tuples of distinct elements in it with at least \(e\) bad
endpoints is bounded by
\[
 \binom re M^{r-e}B^e(k/M)^r \le (2k)^r L^{-ae/2}.
\]
Indeed prescribe the \(e\) positions and count the possible ordered
tuples one label at a time. The inclusion probability for any
particular distinct tuple is \((k)_r/(M)_r\le(k/M)^r\), with
falling factorials. Take \(C=4(A+2)/a\) and
\(e=1+\lfloor Crm/J\rfloor\). If \(e>r\) the prohibited event is
empty. Otherwise the bound is at most \(\exp(-(A+2)rm)\).
Summing over \(2\le r\le m\) gives less than one. Hence a single
deterministic bank works simultaneously for every ordered subtuple.
There is no random hypothesis on primes.

Apply the bound also in reverse. Two cells with different right
positions cannot agree when the later right position is good.
Two different cells with the *same* right position have different
left positions, so the reverse test excludes their equality.
This is why two lists of exceptions suffice. Dilation by \(30R\)
and translation of the labels now give the stated divisibility
and separation after halving.

## Consecutive actual primes with the selected offsets

Use the \(k\) forms
\[
                         30n+7+30R b
\]
for \(b\) in the bank. They avoid 2, 3 and 5 identically. For each
prime \(5<l\le k\) choose \(30n+7=0\bmod l\), leaving
\(30R b\ne0\bmod l\) since all pool primes exceed \(k\). Larger
primes have more classes than forms. Hence the forms are admissible.

For completeness we check the growing parameters in
[Maynard, *Dense clusters of primes in subsets*, Hypothesis 1 and Theorem 3.1](https://compositio.nl/Content/prize2018_maynard.pdf#page=3).
Set \(x=\lceil X/30\rceil,\ H=\lfloor X^\tau/120\rfloor\) and take
the integers in \([x,x+H)\) and the set of all primes.
All images lie inside the required interval. Take \(\alpha=1\) and
\(0<\theta<\min(v,\tau)/2\), with \(v\) as in the
[short interval estimate (1)](gilbreath-growing-depth-local-gcd.md#1-a-short-interval-estimate-for-the-sieve).
Use its exceptional parameter \(B_0\), either 1 or a prime at most
\(\exp(\sqrt{\log\lceil X\rceil})\), eventually coprime to 30 as
explained in §3 there.

The two integer progression conditions follow by rounding, with total
error \(O(x^\theta)\) in the first. For each form, a class of \(n\)
modulo \(q\le x^\theta\) on which the form is coprime to \(q\)
selects one reduced class modulo \(30q\). The normalized denominator
in Hypothesis 1 is \(\varphi(30q)/\varphi(30)\).
The interval for this prime count has length \(30H\).
The cited estimate at \(\lceil X\rceil\) applies uniformly in its
starting point and \(30q\le X^v\), for \((q,B_0)=1\). Replacing
the integral by the unrestricted count of that form using modulus
30 loses at most a logarithmic factor in the summed error, since
\(\varphi(30q)\ge\varphi(30)\varphi(q)\).
The resulting error \(O(X^\tau L\exp(-c' L^{1/4}))\) suffices for
the required relative saving \((\log x)^{-100k^2}\) since
\(k^2\log L=o(L^{1/4})\). Each unrestricted count is asymptotic
to \(30H/(\varphi(30)L)\), so Maynard's density parameter can be
\(1/4\), using \(\varphi(B_0)/B_0\ge1/2\).

The slope is fixed, \(k\le(\log x)^{1/5}\), and every intercept
is at most \(7+L^\gamma/2\le(\log x)/k^2\). The consecutive clause
therefore gives at least
\[
                         \gg H(\log x)^{-k}\exp(-C' k^5)
\]
parameters \(n\) for which \(\gg_\tau\log k\) of the forms give a
string of consecutive primes. Choose \(A\) large enough that this
always gives \(m\) primes and meets both the lower bound on \(k\)
and the density threshold \(1/\log k<1/4\), even at \(m=2\).
Every size-\(m\) selection works for the integer estimates, so take
a consecutive one. Overlap of two such packets forces their parameters
to differ by at most \(L^\gamma\). Greedy disjoint extraction
costs \(O(1+L^\gamma)\). Since
\(k\log L+k^5+\log L=o(L^\eta)\), this proves (1).

## What survives a change to the unscaled labels

Choose \(c\) smaller if necessary so \(m\log 2\le\beta J/2\).
Perturb the selected labels independently by real numbers of absolute
value at most
\[
                         E=15R/2^{m+1}.
\]
A cell at difference depth \(d\ge1\), counting the half-gaps as
depth one, changes by at most \(2^{d-1}E\) by the triangle inequality.
This is at most \(15R/8\). Thus all retained cells remain positive
and pairwise separated by at least \(3\cdot15R/4\). Their own
comparisons of parents retain their strict signs, since the
unperturbed absolute parent difference is at least \(15R\)
before any halving and the total perturbation is smaller.
This conclusion at a cell does not require all its ancestors to
have retained their signs.

In the no-exception regime \(E=L^{\beta-o(1)}\). **Every**
comparison sign is then stable on the whole box. In particular for
the genuine packet in increasing order write \(q_i'=q_i-2v_i\)
with \(v_i\in\{0,1\}\), the alternative orientations of the fixed
\(6k_i\pm1\) bins. All orientations give the same comparison signs.
Let \(Y_{u,i}\) be the cell at depth \(u\) on labels \(i\) through
\(i+u\). Freezing the signs gives the integer identity
\[
             Y_{u,i}(q')=Y_{u,i}(q)+
                         \sum_{j=0}^{u} c_{u,i,j}v_{i+j}.
\]
At depth one the coefficients are \(1,-1\). Each further step
subtracts adjacent coefficient rows and multiplies by the observed
comparison sign. The two extreme coefficients remain \(\pm1\),
and \(c_{u,i,j}\equiv\binom uj\bmod2\), exactly the staggered
Rule 90 coefficients.

Modulo three, imposing the [orientation requirement for entry at
\(u\)](gilbreath-six-collatz.md#what-is-forced) on **all** windows
means that this matrix times \(v\) equals the all-ones column, since
all \(Y_{u,i}(q)\) vanish modulo 3. The last \(m-u\) columns give a
triangular matrix with unit diagonal entries up to signs. Thus every
residue vector has exactly \(3^u\) preimages over \(\mathbb F_3\),
and at most \(2^u\) among binary flips. Integer orientation is a
separate condition. Every solution for this all-ones target changes
at least \(\lfloor m/(u+1)\rfloor\) sites by disjoint windows.
All changed labels are divisible by 5. So actual prime orientations
cannot realize that target for any \(1\le u<m\).
In the longer regime this last exclusion on the actual primes remains
true by divisibility alone, with no fixed comparison matrix claimed.

These packets have an entirely zero binary triangle, large integer
entries, and no ambiguity about the prime signs. They exclude the
shallow entrances on any terminal cone containing a packet.
**OPEN.** A window longer than the packet can draw on outside
heights. The construction does not exclude the isolated survivors
at larger depths or prove Gilbreath's conjecture.

## Finite controls

Run the [checker](../04-computation/experiments/gilbreath_separated_prime_packets.py).

    python3 -B 04-computation/experiments/gilbreath_separated_prime_packets.py
    python3 -OB 04-computation/experiments/gilbreath_separated_prime_packets.py

**FINITE-EXACT.** Direct trial division confirms that
\(1\,000\,043\,508\,007,\ 1\,000\,043\,508\,127,\
1\,000\,043\,508\,307\) are consecutive primes. Here \(R=2\)
is an illustrative scale. The three heights in increasing order
are \(60,90,30\). A separate six-element offset bank consists of
\(1009,1013,1019,1049,1181,1873\). These are parameters for a
synthetic test of the choice before sieving. No simultaneous
primality of six shifted forms is assumed. Both examples pass
every ordered subtuple test. The checker compares all binary
orientation changes against the linear matrix on each subtuple,
checks the mod-three counts and the Pascal coefficients, and
exhausts short tuples for the exception rule.
For the hostile example \(0,2,3\), the two cells ending at the
last position coincide at one and neither is equal to the earlier
value two. Testing only the right endpoints therefore misses this tie.

The checker processes 8,792 ordered tuples for the exception rule.
For the actual and synthetic examples respectively it checks
12 and 1,950 ordered lists and 72 and 75,960 binary changes,
including the unchanged word.
