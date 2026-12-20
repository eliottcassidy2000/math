# The two highest inverse bits and the tripling orbit through 19

Put \(n\ge3,\ k=2^n,\ P=2^k+1,\ H=\langle2\rangle\bmod P\).
For \(j\bmod 2k\) write
\[
             u_j=1+2^j\bmod P,\qquad J=u_{k/2}.
\]
Only \(j=k\) is a nonunit label. These are the
[weight-two labels](fermat-marked-cycles.md#states-one-step-and-the-two-sets-of-marks)
with the adjacent and boundary cases restored. Let \(S\) advance an
index by one, and let \(D=1+S\) on binary words. Rank means the binary
dimension spanned by all cyclic translates. For a word of dyadic
length this is the least \(d\) for which \(D^d\) kills it. Indeed
\(D\) is nilpotent, and its consecutive powers through the last
nonzero one on a word form a basis of that word's translate space.

**PROVED.** On every width the Jacobi signs at the odd labels have
an exact Pascal descent, including across widths. Along the orbit
\(1,3,9,27,\ldots\) of the **exponent**, the merged signs have
rank \(k/4+1\). There is also a binary word on that orbit built
from the [Nim counter](fermat-nim-counter.md). Its rank reaches
\(k/2\) precisely when the two marked halves separate at the
chosen depth. It can detect a missing label even before full rank.
Its first possible nonzero bit tests **19**.

## Predicting a square at 1 or 27

Let \(b_n(j)=[(u_j/P)=-1]\), with the Jacobi symbol and with
\(b_n(k)=0\). For a nonnegative integer \(x\), write \([x]_i\)
for bit \(i\) counted from zero. Then
\[
 b_n(j)=
 \begin{cases}
 [j\equiv2\bmod4],&j\text{ even},\\
 1\oplus[x]_{n-1}\oplus[x]_n,\qquad x=j^{-1}\bmod2k,&j\text{ odd}.
 \end{cases}                                                     \tag{1}
\]
An inverse modulo the small integer \(2k\) determines the sign
modulo the full Fermat number. Of \(1\le j<k\) exactly \(k/2\)
are negative. Indeed the even indices contribute \(k/4\), and
\(j,k-j\) give opposite signs for odd \(j\) by (1).

Let \(H_n(v)\) be the half-square count in the
[fixed-site masks](fermat-fixed-square-counts.md). For \(j\ne k\)
the actual unit counts satisfy
\[
 \big(H_n(u_j),H_n(27u_j)\big)\bmod2
     =[P\text{ prime}]\big(1+b_n(j), b_n(j)\big).               \tag{2}
\]
At a prime \(27\) is a nonsquare, so this is the usual pair of
complementary square tests. At a composite, every unit half count
is even by the [local root calculation](fermat-half-square-kernel.md#three-reads-for-one-vector).
Indeed \(P\) has at least two distinct prime divisors. This explains
a limitation on a punctured test of a square at 1 or 27. Even
assuming primality, for **every** \(1\le j<k\) exactly one of the
two unit equations \(y^2/s=1+2^j\), \(s=1,27\), has a half-start.
These targets differ from 1 at only digit \(j\). In particular
the existence of one-bit near misses at every position is compatible
with the prime pattern.

### Proof of the sign formula

For odd \(a>0\), even \(b\ge4\), the Jacobi symbol
\((2^a+1\,/\,2^b+1)\) is negative precisely when
\(\cos(\pi x/b)>0\), \(x=a^{-1}\bmod2b\), assuming \(\gcd(a,b)=1\).
This is the top-two-bit test for \(b=k\). We give the descent since
neglecting either top bit changes the prediction.

For odd \(a\ge3\) the same cosine sign is obtained from
\(\cos(2\pi y/a)\), where \(y=(2b)^{-1}\bmod a\).
In fact \(ax-2bz=1\) gives \(z\equiv-y\bmod a\).
The distance from \(z/a\) modulo one to either quarter point
is at least \(1/(4a)\), while \(x/(2b)\) differs from \(z/a\)
by \(1/(2ab)<1/(4a)\). Use the second prediction also at \(b=2\).
It then says negative exactly for \(a\equiv1\bmod4\), by the
inverse of 4 modulo \(a\). This agrees with the symbol modulo 5.
At \(a=1\) the answer is negative for all even \(b\), by reciprocity
with 3, and the first prediction agrees when \(b\ge4\).

Above these endpoints replace the larger of \(a,b\) by its
absolute least residue modulo twice the smaller. This decreases
it strictly and preserves the parities and coprimality. The symbol
is unchanged. Reciprocity permits swapping numerator and denominator
and replacing a negative exponent by its positive opposite costs
only a power of 2, a square modulo \(2^d+1\) for the smaller
\(d\ge3\) in the Jacobi sense. For descent in \(a\), the first
cosine is unchanged by reducing up to sign. For descent in \(b\)
the second is unchanged. This proves the odd case.

For even \(j\ne0,k\bmod 2k\) write \(q=\gcd(j,k)\), \(B=2^q\).
The reduced exponents \(j/q,k/q\) are coprime, odd and even
respectively. Apply the same Euclidean descent to \(B^a+1,B^b+1\)
until the odd exponent reaches one. At every reduction the smaller
exponent is at least two, so both reciprocity and sign reversal
are free. The endpoint is the symbol of 2 modulo \(B+1\), negative
just for \(q=2\). The cases \(j=0,k\) follow directly.

## A Pascal identity between consecutive Fermat indices

Let \(t_n(j)=b_n(j)[j\text{ odd}]\). Then
\[
 D^k t_n(j)=[j\text{ odd}],\qquad
 t_m=S^{(k-2^m)/2}D^{k-2^m}t_n\qquad(3\le m\le n),            \tag{3}
\]
where shorter words are extended periodically. In particular the
rank of \(t_n\) is \(k+2\).

Indeed \((j+k)^{-1}\equiv j^{-1}+k\bmod 2k\) on odd labels,
so the top bit toggles. For \(n\ge4\) compare the two odd indices
\(j+k/4\) and \(j+3k/4\). Their inverses differ by \(-k/2\bmod2k\)
by the expansion of the inverse at a shift of \(k/2\), using that
an odd square is 1 modulo 4. Thus the XOR of (1) at these two sites
is bit \(n-1\) of the first inverse. Modulo \(k\) that inverse is
\(j^{-1}-k/4\), since \((k/4)^2=0\bmod k\). The borrow makes the
bit \(1\oplus[j^{-1}]_{n-2}\oplus[j^{-1}]_{n-1}\), exactly the
prediction one width below. Both sides are zero at even sites.
Hence \(t_{n-1}=S^{k/4}D^{k/2}t_n\), giving (3) by iteration.

There is a separate time coordinate. Write \(L=k/2\) and
\(j_i=3^i\bmod2k\) for \(i\bmod L\). The substitution \(j=2v+1\)
turns multiplication of the exponent by 3 into \(v\mapsto3v+1\)
modulo \(k\), the unhalved affine step. The exact half-return
\(3^{L/2}=1+k\bmod 2k\) follows by squaring from \(3^2=1+8\).
Consequently \(b_n(j_{i+L/2})=1+b_n(j_i)\) and the time word
has rank \(L/2+1\). Neither this affine step nor (3) assumes an
integer Collatz itinerary. By (2) the word of **actual** bits
\(H_n(27u_{j_i})\bmod2\) has this rank at a prime and zero rank
at a composite. The Jacobi prediction has the stated rank in both
cases, so observing just its rank cannot distinguish them.

## The prefix products and a full-rank test

Use the [Nim arrival count on units](fermat-nim-counter.md#why-the-nim-read-works-and-why-a-final-xor-alone-fails)
and write
\[
 U=(\mathbb Z/P)^\times,\quad B_l=\langle2,3\rangle U^{2^l},
 \qquad f_l(v)=\tau(C_l(v))=[v\in B_l].
\]
Here \(l\) is a nonnegative integer, \(\tau\) is binary digit parity,
and \(C_l(v)\) counts the triples giving
\(2^a(3/4)^b x^{2^l}=v\) with \(0\le a<2k,\ 0\le b<2^l\)
and \(1\le x<P\). In the multiplicative quotient by rotations,
\(3/4\) can be replaced by \(3/2\), the displacement multiplier on
the one-halving Collatz branch. Form
\[
 P_0=1,\qquad P_{i+1}=P_i u_{j_i},\qquad
 w_l(i)=f_l(P_i)+f_l(P_{i+1})\quad(0\le i<L).
\]
Take cyclic translates of this **length-\(L\) block**, resetting
\(P_0\) at its start. Then
\[
 \boxed{\begin{aligned}
 \operatorname{rank} w_l=L&\iff J\notin B_l,\\
 \operatorname{rank} w_l=0&\iff
              u_j\in B_l\text{ for every }j\ne k\bmod2k .
 \end{aligned}}                                                   \tag{4}
\]
Thus at \(n\ge5,\ l=k/4-n-2\), the rank is \(L\) at every
composite and zero at every prime, by the
[depth cutoff](fermat-nim-counter.md#exactly-when-the-first-one-appears).
In particular full rank here is equivalent to a zero among the
[two Pascal masks](fermat-fixed-square-counts.md) for \(n\ge33\).

**Proof.** The powers of \(-3\) modulo \(2k\) exhaust the \(L\)
indices \(1\bmod4\), by the half-return and their order. Changing
\(j\) to \(-j\) multiplies \(u_j\) by a rotation. Therefore
\[
 P_L H=\left(\prod_{a=0}^{L-1}(1+2\cdot 16^a)\right)H
       =(1-2^L)H=JH .
\]
The product identity follows recursively by pairing opposite
factors, since \(16^{L/2}=-1\bmod P\). The last equality uses
\(1-2^L=2^{-L}J\). The XOR of the block is \(1+f_l(J)\) by
telescoping. For length \(L\) a power of two, \(D^{L-1}\)
sums all positions, so full rank is equivalent to odd XOR.

The block is zero exactly when all prefixes lie in \(B_l\),
equivalently when each successive factor does. By reversal of
indices this tests all odd \(j\). Now \(u_j u_{j+k}=u_{2j+k}\).
For each nonzero even \(t\ne k\bmod2k\), choosing \(j=(t-k)/2\)
reduces the 2-adic valuation by one. This proves membership for
the remaining labels by induction, with \(u_0=2\).

At \(l=1\) no second array is needed. For any unit \(z\),
\[
 f_1(z)=\tau\!\left(H_n(z)+H_n(27z)\right).
\]
At most one summand is positive since 27 is a nonsquare at some
prime. A positive summand is \(2^{\omega(P)-1}\), and having
either summand positive is precisely membership in \(B_1\),
as 2 is a square at every component and \(27=3\cdot3^2\).
Thus (4) uses the same half-square counts as (2), with a different
choice of digit read and of targets. Just taking the low bit in
(2) forgets every occupied unit pile in the composite case.

The prefix read matters. At \(F_9\) with \(l=2\), the individual
bits \(1+f_l(u_{j_i})\) have rank 253, while the prefix changes
have rank 256. Even before the depth cutoff these can be informative.
At \(F_8\) with \(l=1\), \(J\in B_l\) but the block has rank 126.

### The first possible change

The initial factors are \(3,9,1+2^9=27\cdot19\).
Thus \(w_l(0)=w_l(1)=0\) and \(w_l(2)=1+f_l(19)\) exactly.
The Jacobi bit at 19 is \([3\mid n]\), by reciprocity with
19 and the six residues \(2^n\bmod18\) for \(n\ge3\).
In particular the expected square at \(n=33\) is \(513\),
since 19 and 27 both have negative sign. If 19 is admitted,
the next test is \(87211\), by
\(1+2^{27}=(1+2^9)\cdot3\cdot87211\) modulo \(P\).
The initial changes in (4) are about membership in \(B_l\),
which can be stricter than the merged sign predicts.

## Where the high Pascal layer goes

For each prime \(p\mid P\) write \(g_p(j)=[(u_j/p)=-1]\),
with \(g_p(k)=0\). Then
\[
 D^{2k-4}g_p(j)=[j\text{ odd}]\,[(J/p)=-1].                    \tag{5}
\]
Indeed
\[
 D^{2k-2k/2^a} g_p(j)=g_p(2^aj+k),\quad 1\le a\le n-1 .
\]
The first step uses \(u_j u_{j+k}=u_{2j+k}\). Both exceptional
arguments \(0,k\) work with the zero convention since 2 is a
square. The next step adds the translate by \(k/2^a\), producing
the same two-factor identity on the right. At \(a=n-1\) the
arguments are \(0,k,k/2,3k/2\), and the last two labels agree up
to rotation. This gives (5).

Consequently the local rank is at most \(2k-2\), with equality
exactly at \(v_2(p-1)=n+2\), since \(J\) has order \(4k\)
modulo \(p\). At a composite the primes of this depth occur with
even total multiplicity, by multiplication modulo \(8k\), so the
highest layer cancels in the global Jacobi sum. In contrast to
the full rank \(2k-2\) possible locally, the global word has
rank \(k+2\) even with the even positions included, by (1) and (3).
The global rank and the local upper bound also differ at \(n=3\), where the global rank is
10 and the local upper bound 14 is unattained.

**OPEN.** The formulas establish a constraint at every width,
but the merged signs automatically satisfy it. For uniform failure
one needs an actual lost arrival, for instance a proof that some
odd label misses \(B_l\) at the specified depth at every \(n\ge33\).
Full rank of the prediction alone does not supply an arrival count.

## Controls

**FINITE-EXACT.** The [checker](../04-computation/experiments/fermat_inverse_marks.py)
tests (1) at every index of the doubled period for \(3\le n\le11\),
the consecutive and iterated descents in this range, and the
cosine criterion over all coprime odd and even exponents through
128. It computes the prime half counts directly at \(F_3,F_4\).
For \(F_5\) through \(F_9\) it uses the certified complete
decompositions from the [degree checker](../04-computation/experiments/fermat_multiplicative_degree.py),
tests the local ranks, and computes the individual and prefix ranks
at \(l=1,2,3\).

    python3 -B 04-computation/experiments/fermat_inverse_marks.py


<details>
<summary>Exact output and SHA-256 checksums</summary>

```text
coprime exponent pairs 3358
n, merged, time 3 10 3
n, merged, time 4 18 5
n, merged, time 5 34 9
n, merged, time 6 66 17
n, merged, time 7 130 33
n, merged, time 8 258 65
n, merged, time 9 514 129
n, merged, time 10 1026 257
n, merged, time 11 2050 513
n, local ranks 5 [62, 62]
depth, individual, prefix, first 1 16 16 2
depth, individual, prefix, first 2 16 16 2
depth, individual, prefix, first 3 16 16 2
n, local ranks 6 [126, 126]
depth, individual, prefix, first 1 32 32 5
depth, individual, prefix, first 2 32 32 5
depth, individual, prefix, first 3 32 32 5
n, local ranks 7 [254, 254]
depth, individual, prefix, first 1 64 64 2
depth, individual, prefix, first 2 64 64 2
depth, individual, prefix, first 3 64 64 2
n, local ranks 8 [502, 502]
depth, individual, prefix, first 1 126 126 3
depth, individual, prefix, first 2 128 128 3
depth, individual, prefix, first 3 128 128 3
n, local ranks 9 [1018, 1022, 1022]
depth, individual, prefix, first 1 256 256 2
depth, individual, prefix, first 2 253 256 2
depth, individual, prefix, first 3 255 256 2

48713a64ed4d483a46d6cc959cc84b7af9d76dc93a3be28ee625d8c58a7f4c6e fermat_inverse_marks.py
7c38d9b15a2efdd729fef74b747f265a2e4b69d2dcaee3d7c54aded21b5ffc85 stdout
```

</details>
